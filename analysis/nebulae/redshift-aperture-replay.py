"""P-0054 fixed-source aperture replay for already selected PHANGS regions.

Default invocation and --self-test use synthetic arrays only.  The explicit
--score mode reads the pinned PHANGS catalogue and writes derived aggregates
to the ignored local input directory unless an output path is supplied.
"""

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.stats import ncx2

from catalog import FITS_SHA, components, load_catalog, select


ROOT = Path(__file__).resolve().parents[2]
META_PATH = ROOT / ".git/asap-session-inputs/phangs-alma-galaxies-design.tsv"
META_SHA256 = "ea0d6072807abba5d9472d993bae20c78ec3fbb60ee1c5c054ae7e4cf136a80a"
REFERENCE_PATH = ROOT / "results/nebulae/mixing.json"
DEFAULT_OUTPUT = ROOT / ".git/asap-session-inputs/redshift-aperture-replay.json"

H0 = 70.0
OMEGA_M = 0.3
C_KM_S = 299792.458
REDSHIFTS = (0.02, 0.05, 0.10, 0.20)
APERTURE_RADIUS_ARCSEC = 1.5
SEEING_FWHM_ARCSEC = 1.4
ARCSEC_PER_RAD = 180.0 * 3600.0 / math.pi
FWHM_SIGMA = 2.0 * math.sqrt(2.0 * math.log(2.0))
SUMMARY_KEYS = (
    "full_pooled",
    "full_resolved",
    "fiber_pooled",
    "fiber_resolved",
    "aperture_term",
    "mixing_term",
    "total",
    "captured_halpha_fraction",
)


def text(value):
    if isinstance(value, (bytes, np.bytes_)):
        return value.decode("utf-8", errors="strict").strip()
    return str(value).strip()


def normalize_name(value):
    return "".join(character for character in text(value).casefold() if character.isalnum())


def load_host_metadata(path=META_PATH):
    blob = Path(path).read_bytes()
    digest = hashlib.sha256(blob).hexdigest()
    if digest != META_SHA256:
        raise ValueError(f"PHANGS–ALMA metadata digest mismatch: {digest}")

    lines = blob.decode("utf-8-sig").splitlines()
    header_index = next(
        (i for i, line in enumerate(lines) if line.split("\t")[:4] == ["Name", "Dist", "_RAJ2000", "_DEJ2000"]),
        None,
    )
    if header_index is None:
        raise ValueError("VizieR metadata header is missing or changed")

    rows = {}
    reader = csv.DictReader(lines[header_index:], delimiter="\t")
    for row in reader:
        name = (row.get("Name") or "").strip()
        if not name:
            continue
        try:
            distance_mpc = float(row["Dist"])
            ra_deg = float(row["_RAJ2000"])
            dec_deg = float(row["_DEJ2000"])
        except (KeyError, TypeError, ValueError):
            # VizieR's unit and dashed separator rows are not source records.
            continue
        key = normalize_name(name)
        if not key or key in rows:
            raise ValueError(f"Duplicate or invalid normalized host name: {name!r}")
        if not (distance_mpc > 0 and math.isfinite(distance_mpc)):
            raise ValueError(f"Invalid distance for {name!r}")
        if not (math.isfinite(ra_deg) and math.isfinite(dec_deg) and -90 <= dec_deg <= 90):
            raise ValueError(f"Invalid sky position for {name!r}")
        rows[key] = {
            "name": name,
            "distance_mpc": distance_mpc,
            "ra_deg": ra_deg % 360.0,
            "dec_deg": dec_deg,
        }
    if not rows:
        raise ValueError("The PHANGS–ALMA metadata table contains no usable host rows")
    return rows


def join_hosts(catalog_names, metadata):
    joined = {}
    seen = set()
    for host in sorted({text(name) for name in catalog_names}):
        key = normalize_name(host)
        if key in seen:
            raise ValueError(f"Multiple catalogue host labels normalize to {key!r}")
        seen.add(key)
        if key not in metadata:
            raise ValueError(f"No unique PHANGS–ALMA metadata match for {host!r}")
        joined[host] = metadata[key]
    if len(joined) != 19:
        raise ValueError(f"Expected complete support for 19 catalogue hosts, found {len(joined)}")
    return joined


def gnomonic_offsets(ra_deg, dec_deg, center_ra_deg, center_dec_deg):
    """Return tangent-plane xi, eta in radians, centered on the published host."""
    ra = np.radians(np.asarray(ra_deg, dtype=float))
    dec = np.radians(np.asarray(dec_deg, dtype=float))
    ra0 = math.radians(center_ra_deg % 360.0)
    dec0 = math.radians(center_dec_deg)
    dra = (ra - ra0 + math.pi) % (2 * math.pi) - math.pi
    sin_dec, cos_dec = np.sin(dec), np.cos(dec)
    sin_dec0, cos_dec0 = math.sin(dec0), math.cos(dec0)
    denominator = sin_dec0 * sin_dec + cos_dec0 * cos_dec * np.cos(dra)
    if np.any(~np.isfinite(denominator)) or np.any(denominator <= 0):
        raise ValueError("A region lies outside the host-centered gnomonic hemisphere")
    xi = cos_dec * np.sin(dra) / denominator
    eta = (cos_dec0 * sin_dec - sin_dec0 * cos_dec * np.cos(dra)) / denominator
    return xi, eta


def angular_diameter_distance_mpc(redshift):
    if redshift <= 0:
        raise ValueError("Target redshift must be positive")
    e = lambda z: math.sqrt(OMEGA_M * (1 + z) ** 3 + 1 - OMEGA_M)
    comoving = C_KM_S / H0 * quad(lambda z: 1.0 / e(z), 0.0, redshift, epsabs=1e-12, epsrel=1e-12)[0]
    return comoving / (1 + redshift)


def seeing_capture_fraction(separation_arcsec, aperture_radius_arcsec=APERTURE_RADIUS_ARCSEC,
                            fwhm_arcsec=SEEING_FWHM_ARCSEC):
    separation = np.asarray(separation_arcsec, dtype=float)
    if np.any(~np.isfinite(separation)) or np.any(separation < 0):
        raise ValueError("Angular separations must be finite and nonnegative")
    if aperture_radius_arcsec <= 0 or fwhm_arcsec <= 0:
        raise ValueError("Aperture radius and seeing FWHM must be positive")
    sigma = fwhm_arcsec / FWHM_SIGMA
    return ncx2.cdf((aperture_radius_arcsec / sigma) ** 2, df=2,
                    nc=(separation / sigma) ** 2)


def geometric_capture_fraction(separation_arcsec, aperture_radius_arcsec=APERTURE_RADIUS_ARCSEC):
    separation = np.asarray(separation_arcsec, dtype=float)
    return (separation <= aperture_radius_arcsec).astype(float)


def projected_separations_arcsec(xi, eta, host_distance_mpc, target_da_mpc):
    if host_distance_mpc <= 0 or target_da_mpc <= 0:
        raise ValueError("Distances must be positive")
    # xi and eta are dimensionless tangent-plane coordinates.  Multiplication
    # by the host distance gives the fixed projected lengths; division by D_A
    # returns their target angular offsets from the published galaxy center.
    radius_mpc = host_distance_mpc * np.hypot(np.asarray(xi), np.asarray(eta))
    return radius_mpc / target_da_mpc * ARCSEC_PER_RAD


def metrics_from_capture(flux, capture):
    flux = np.asarray(flux, dtype=float)
    capture = np.asarray(capture, dtype=float)
    if flux.ndim != 2 or flux.shape[1] != 4 or capture.shape != (len(flux),):
        raise ValueError("Expected N×4 fluxes and N capture fractions")
    if np.any(~np.isfinite(capture)) or np.any((capture < 0) | (capture > 1)):
        raise ValueError("Capture fractions must lie in [0,1]")
    full = components(flux)
    if full is None or np.any(flux[:, 2] <= 0):
        return None
    positive = capture > 0
    if not np.any(positive):
        return None
    fiber = components(flux[positive] * capture[positive, None])
    if fiber is None:
        return None
    aperture_term = fiber["resolved"] - full["resolved"]
    mixing_term = fiber["pooled"] - fiber["resolved"]
    total = fiber["pooled"] - full["resolved"]
    captured_halpha = float(np.sum(flux[:, 2] * capture) / np.sum(flux[:, 2]))
    if not math.isclose(total, aperture_term + mixing_term, rel_tol=0.0, abs_tol=2e-12):
        raise AssertionError("Aperture/mixing decomposition failed")
    return {
        "full_pooled": float(full["pooled"]),
        "full_resolved": float(full["resolved"]),
        "fiber_pooled": float(fiber["pooled"]),
        "fiber_resolved": float(fiber["resolved"]),
        "aperture_term": float(aperture_term),
        "mixing_term": float(mixing_term),
        "total": float(total),
        "captured_halpha_fraction": captured_halpha,
    }


def summarize(values):
    values = np.asarray(values, dtype=float)
    if values.size == 0:
        return None
    return {
        "median": float(np.median(values)),
        "q25": float(np.quantile(values, 0.25)),
        "q75": float(np.quantile(values, 0.75)),
    }


def summarize_hosts(host_metrics):
    out = {"n_usable_hosts": len(host_metrics)}
    for key in SUMMARY_KEYS:
        out[key] = summarize([row[key] for row in host_metrics.values()])
    return out


def reference_components_by_host(catalog_table, keep, flux, reference):
    names = [text(x) for x in catalog_table["GAL_NAME"]]
    normalized_to_rows = {}
    for row_i, name in enumerate(names):
        normalized_to_rows.setdefault(normalize_name(name), []).append(row_i)
    ref_hosts = reference["primary"]["hosts"]
    if len(ref_hosts) != 19:
        raise ValueError("Saved I-0010 primary reference does not have 19 hosts")
    host_rows = {}
    for host in sorted(ref_hosts):
        key = normalize_name(host)
        all_rows = normalized_to_rows.get(key, [])
        selected_rows = np.asarray([i for i in all_rows if keep[i]], dtype=int)
        if not len(selected_rows):
            raise ValueError(f"No selected raw-flux regions for reference host {host}")
        values = components(flux[selected_rows])
        saved = ref_hosts[host]
        if values is None or values["n"] != saved["n"]:
            raise ValueError(f"I-0010 selected count/reference mismatch for {host}")
        if not np.allclose(values["summed_flux"], saved["summed_flux"], rtol=2e-12, atol=1e-8):
            raise ValueError(f"I-0010 full-flux history mismatch for {host}")
        if not np.allclose([values["pooled"], values["resolved"], values["D"]],
                           [saved["pooled"], saved["resolved"], saved["D"]], rtol=0, atol=2e-11):
            raise ValueError(f"I-0010 full-proxy history mismatch for {host}")
        host_rows[host] = selected_rows
    return host_rows


def score():
    metadata = load_host_metadata()
    catalog_table = load_catalog(ROOT / "results/nebulae/phangs-dr11.fits.gz")
    keep, flux, cutflow = select(catalog_table, corrected=False, three_bpt=False, snr=5)
    reference = json.loads(REFERENCE_PATH.read_text(encoding="utf-8"))
    host_rows = reference_components_by_host(catalog_table, keep, flux, reference)
    catalog_names = [text(catalog_table["GAL_NAME"][i]) for i in np.flatnonzero(keep)]
    joined_rows = join_hosts(catalog_names, metadata)
    joined_by_key = {normalize_name(host): row for host, row in joined_rows.items()}
    reference_keys = {normalize_name(host) for host in host_rows}
    if set(joined_by_key) != reference_keys:
        raise ValueError("Selected catalogue hosts and I-0010 reference support differ")

    target_da = {z: angular_diameter_distance_mpc(z) for z in REDSHIFTS}
    captures = {"seeing": {}, "hard_edge": {}}
    for variant in captures:
        captures[variant] = {z: {} for z in REDSHIFTS}
    result_by_variant = {"seeing": {}, "hard_edge": {}}
    for host, selected_rows in host_rows.items():
        host_meta = joined_by_key[normalize_name(host)]
        xi, eta = gnomonic_offsets(
            catalog_table["RAJ2000"][selected_rows],
            catalog_table["DECJ2000"][selected_rows],
            host_meta["ra_deg"], host_meta["dec_deg"],
        )
        for z in REDSHIFTS:
            separation = projected_separations_arcsec(
                xi, eta, host_meta["distance_mpc"], target_da[z]
            )
            captures["seeing"][z][host] = seeing_capture_fraction(separation)
            captures["hard_edge"][z][host] = geometric_capture_fraction(separation)
            for variant in result_by_variant:
                result_by_variant[variant].setdefault(z, {})[host] = metrics_from_capture(
                    flux[selected_rows], captures[variant][z][host]
                )

    summary = {}
    for variant, by_z in result_by_variant.items():
        redshift_rows = {}
        for z in REDSHIFTS:
            usable = {host: row for host, row in by_z[z].items() if row is not None}
            redshift_rows[f"{z:.2f}"] = summarize_hosts(usable)
        first_z, last_z = 0.02, 0.10
        paired = {
            host: (by_z[first_z][host], by_z[last_z][host])
            for host in host_rows
            if by_z[first_z][host] is not None and by_z[last_z][host] is not None
        }
        delta_summary = {"n_paired_usable_hosts": len(paired), "support_gate_passed": len(paired) >= 15}
        for key in SUMMARY_KEYS:
            differences = [last[key] - first[key] for first, last in paired.values()]
            delta_summary[key + "_change_0p02_to_0p10"] = summarize(differences)
        absolute_total = [abs(last["total"] - first["total"]) for first, last in paired.values()]
        median_abs_total = float(np.median(absolute_total)) if absolute_total else None
        delta_summary["median_absolute_total_change_dex"] = median_abs_total
        delta_summary["materially_large_at_0p03_dex"] = (
            bool(len(paired) >= 15 and median_abs_total >= 0.03) if median_abs_total is not None else False
        )
        summary[variant] = {"by_target_redshift": redshift_rows,
                            "paired_change_0p02_to_0p10": delta_summary}

    return {
        "protocol": "P-0054",
        "status": "fixed-source aperture replay; no real redshift evolution inferred",
        "input_selection": {"reference": "I-0010 primary raw flux, 5 sigma, two BPT, calibration domain",
                            "catalogue_cutflow": cutflow,
                            "reference_hosts": len(host_rows),
                            "matched_hosts": len(joined_by_key),
                            "phangs_muse_decompressed_fits_sha256": FITS_SHA,
                            "phangs_alma_metadata_sha256": META_SHA256,
                            "i0010_summary_sha256": hashlib.sha256(REFERENCE_PATH.read_bytes()).hexdigest()},
        "design": {"target_redshifts": list(REDSHIFTS), "H0_km_s_mpc": H0,
                   "omega_m": OMEGA_M, "fiber_diameter_arcsec": 2 * APERTURE_RADIUS_ARCSEC,
                   "seeing_fwhm_arcsec": SEEING_FWHM_ARCSEC,
                   "angular_diameter_distances_mpc": {f"{z:.2f}": target_da[z] for z in REDSHIFTS}},
        "assumptions": [
            "Fixed selected PHANGS regions are point sources; their line fluxes and ratios do not evolve.",
            "The published galaxy center defines the fiber center; original gnomonic offsets are scaled by PHANGS–ALMA distance then divided by target angular-diameter distance.",
            "One capture fraction multiplies all four lines for each region; luminosity-distance dimming is a common factor and cancels in proxies and captured H-alpha fractions.",
            "No noise, diffuse gas, spectral bandpass shifts, source evolution, or redshift-dependent detection is modeled.",
            "Seeing uses the exact noncentral chi-square CDF; hard circular edges are a no-seeing sensitivity.",
        ],
        "results": summary,
    }


def self_test():
    checks = 0
    # Varied line ratios exercise nonzero aperture and mixing terms.
    scale = np.array([1.0, 1.7, 2.8, 4.1, 0.9])
    flux = np.column_stack((scale, scale * np.array([2.5, 3.1, 2.2, 4.0, 1.8]),
                            scale * np.array([2.0, 1.6, 2.4, 3.0, 1.2]),
                            scale * np.array([0.45, 0.32, 0.72, 0.55, 0.28])))
    capture = np.array([0.95, 0.72, 0.31, 0.08, 0.0])
    result = metrics_from_capture(flux, capture)
    assert result is not None
    assert math.isclose(result["total"], result["aperture_term"] + result["mixing_term"], abs_tol=2e-12)
    checks += 1

    scaled = metrics_from_capture(flux * 1234.5, capture)
    assert scaled is not None
    for key in SUMMARY_KEYS:
        assert math.isclose(result[key], scaled[key], rel_tol=2e-12, abs_tol=2e-12), key
    checks += 1

    sigma = SEEING_FWHM_ARCSEC / FWHM_SIGMA
    expected_center = 1.0 - math.exp(-(APERTURE_RADIUS_ARCSEC ** 2) / (2 * sigma ** 2))
    actual_center = float(seeing_capture_fraction(np.array([0.0]))[0])
    assert math.isclose(actual_center, expected_center, rel_tol=0, abs_tol=2e-14)
    checks += 1

    far = float(seeing_capture_fraction(np.array([100.0]))[0])
    assert far < 1e-14
    checks += 1

    edge = geometric_capture_fraction(np.array([0.0, 1.5, 1.500001]))
    assert np.array_equal(edge, np.array([1.0, 1.0, 0.0]))
    checks += 1

    # Constant O3N2 means both pooled and resolved proxies stay invariant
    # under every spatial selection, even with strongly unequal H-alpha flux.
    constant_ratio_flux = np.column_stack((scale, 3.0 * scale, 2.0 * scale, 0.6 * scale))
    constant = metrics_from_capture(constant_ratio_flux, capture)
    assert constant is not None
    assert max(abs(constant[k]) for k in ("aperture_term", "mixing_term", "total")) < 2e-12
    checks += 1

    full_aperture = seeing_capture_fraction(np.array([0.0, 5.0, 30.0]), aperture_radius_arcsec=1e6)
    assert np.allclose(full_aperture, 1.0, rtol=0, atol=2e-14)
    all_captured = metrics_from_capture(flux, np.ones(len(flux)))
    assert all_captured is not None
    assert abs(all_captured["aperture_term"]) < 2e-12
    assert abs(all_captured["fiber_pooled"] - all_captured["full_pooled"]) < 2e-12
    assert abs(all_captured["fiber_resolved"] - all_captured["full_resolved"]) < 2e-12
    assert abs(all_captured["total"] - all_captured["mixing_term"]) < 2e-12
    assert abs(all_captured["captured_halpha_fraction"] - 1) < 1e-15
    checks += 1

    xi, eta = gnomonic_offsets(np.array([359.999, 0.001]), np.array([0.0, 0.0]), 0.0, 0.0)
    assert np.allclose(xi, np.tan(np.radians([-0.001, 0.001])), atol=2e-15, rtol=0)
    assert np.allclose(eta, 0.0, atol=2e-15, rtol=0)
    checks += 1

    center_x, center_y = gnomonic_offsets(np.array([12.0]), np.array([-20.0]), 12.0, -20.0)
    assert abs(center_x[0]) < 1e-15 and abs(center_y[0]) < 1e-15
    checks += 1

    distances = [angular_diameter_distance_mpc(z) for z in REDSHIFTS]
    assert all(math.isfinite(d) and d > 0 for d in distances)
    assert distances[0] < distances[1] < distances[2] < distances[3]
    checks += 1

    assert normalize_name("NGC 0628") == normalize_name("ngc-0628")
    checks += 1
    print(f"P-0054: {checks} synthetic assertions passed; no catalogue rows or aperture outcomes read")


def metadata_check():
    metadata = load_host_metadata()
    reference = json.loads(REFERENCE_PATH.read_text(encoding="utf-8"))
    joined = join_hosts(reference["primary"]["hosts"].keys(), metadata)
    print(json.dumps({"protocol": "P-0054", "metadata_rows": len(metadata),
                      "reference_hosts_joined": len(joined), "sha256_verified": META_SHA256,
                      "metadata_only": True}, indent=2))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--self-test", action="store_true", help="run synthetic checks only")
    modes.add_argument("--metadata-check", action="store_true", help="verify the host table only")
    modes.add_argument("--score", action="store_true", help="run the fixed-source aperture replay")
    parser.add_argument("--output", type=Path, default=DEFAULT_OUTPUT)
    args = parser.parse_args()
    if args.metadata_check:
        metadata_check()
    elif args.score:
        report = score()
        args.output.write_text(json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8")
        print(f"Wrote P-0054 aggregates to {args.output}")
    else:
        self_test()


if __name__ == "__main__":
    main()
