"""P-0064 MaNGA fixed-map fibre replay with a fitted-gas sensitivity."""
import argparse
import hashlib
import importlib.util
import json
from pathlib import Path
import re

from astropy.io import fits
import numpy as np

from catalog import INTERCEPT, SLOPE, in_domain, o3n2
from transfer import MANGA_LINES, bpt, manga_measurements


ROOT = Path(__file__).resolve().parents[2]
BLOCK = ROOT / "results/nebulae/feedback"
INPUT = ROOT / ".git/asap-session-inputs/manga-feedback"
BUNDLE = BLOCK / "manga-spaxels.npz"
MANIFEST = BLOCK / "transfer-sources.json"
TARGETS = (0.02, 0.05, 0.10, 0.20)
MIN_NATIVE_MAPS = 60
MIN_SELECTED_SPAXELS = 30

spec = importlib.util.spec_from_file_location(
    "phangs_aperture_replay", Path(__file__).with_name("redshift-aperture-replay.py"))
phangs = importlib.util.module_from_spec(spec)
spec.loader.exec_module(phangs)


def digest(path):
    with path.open("rb") as file:
        return hashlib.file_digest(file, "sha256").hexdigest()


def native_map(path, source_hash, plate, archived_flux):
    if digest(path) != source_hash:
        raise ValueError(f"{plate}: native archive hash mismatch")
    with fits.open(path, memmap=False) as hdus:
        if hdus[0].header["PLATEIFU"] != plate:
            raise ValueError(f"{plate}: native archive identity mismatch")
        sky = hdus["SPX_SKYCOO"]
        if (sky.header["BUNIT"].strip() != "arcsec" or sky.header["C1"] != "On-sky X"
                or sky.header["C2"] != "On-sky Y"):
            raise ValueError(f"{plate}: unknown SPX_SKYCOO convention")
        offsets = np.array(sky.data, dtype=float)
        flux = hdus["EMLINE_GFLUX"]
        channel = {v.strip(): int(k[1:]) - 1 for k, v in flux.header.items()
                   if re.fullmatch(r"C\d+", k)}
        native_flux = flux.data[[channel[name] for name in MANGA_LINES]]
        if offsets.shape != (2, *archived_flux.shape[1:]):
            raise ValueError(f"{plate}: flux and sky grid shape mismatch")
        if not np.array_equal(native_flux, archived_flux, equal_nan=True):
            raise ValueError(f"{plate}: archived flux planes differ from the native sky grid")
    return offsets.reshape(2, -1)


def fit_all(planes):
    flux = planes["EMLINE_GFLUX"].reshape(6, -1).T.astype(float)
    masks = planes["EMLINE_GFLUX_MASK"].reshape(6, -1).T
    return flux, ((masks == 0) & np.isfinite(flux)).all(axis=1)


def integrated_proxy(fitted_flux, weight):
    summed = weight @ fitted_flux
    if not np.all(np.isfinite(summed) & (summed > 0)):
        return None
    h_beta, o, h_alpha, n, s1, s2 = summed
    q = o3n2(summed[:4])
    log_o = np.log10(o / h_beta)
    if not (in_domain(q) and bpt(log_o, np.log10(n/h_alpha), 0.05, 0.61, 1.3)
            and bpt(log_o, np.log10((s1+s2)/h_alpha), 0.32, 0.72, 1.30)):
        return None
    return float(INTERCEPT-SLOPE*q)


def evaluate_host(centers, flux, selection, all_flux, valid_fitted, distances, capture_function):
    sky_valid = np.isfinite(centers).all(axis=0)
    selection = selection & sky_valid
    valid_fitted = valid_fitted & sky_valid
    if selection.sum() < MIN_SELECTED_SPAXELS:
        return None
    angular = np.hypot(*centers[:, sky_valid])
    rows = {}
    for z, ratio in zip(TARGETS, distances):
        capture = capture_function(angular * ratio)
        selected = phangs.metrics_from_capture(flux[selection], capture[selection[sky_valid]])
        if selected is None:
            rows[z] = None
            continue
        all_proxy = integrated_proxy(all_flux[valid_fitted], capture[valid_fitted[sky_valid]])
        rows[z] = {
            **selected, "all_fitted_pooled": all_proxy,
            "inclusion_term": None if all_proxy is None else all_proxy - selected["fiber_pooled"],
        }
    return rows


def summary(episodes):
    summary_keys = ("aperture_term", "mixing_term", "total", "captured_halpha_fraction",
                    "inclusion_term")
    redshifts = {}
    for z in TARGETS:
        items = [episode[z] for episode in episodes if episode[z] is not None]
        redshifts[str(z)] = {"selected_hosts": len(items),
                            "both_samples_hosts": sum(row["inclusion_term"] is not None for row in items),
                            **{key: phangs.summarize([i[key] for i in items if i[key] is not None])
                               for key in summary_keys}}
    pairs = [(r[0.02], r[0.10]) for r in episodes
             if r[0.02] is not None and r[0.10] is not None]
    common = [(a, b) for a, b in pairs if a["inclusion_term"] is not None and b["inclusion_term"] is not None]
    changes = {key: [b[key]-a[key] for a, b in (common if key == "inclusion_term" else pairs)]
               for key in summary_keys}
    parts = {key: {"signed": phangs.summarize(values), "absolute": phangs.summarize(np.abs(values).tolist())}
             for key, values in changes.items()}
    material = len(pairs) >= 30 and parts["total"]["absolute"]["median"] >= 0.03
    inclusion_exceeds = bool(common) and parts["inclusion_term"]["absolute"]["median"] > 0.01
    return {
        "per_redshift": redshifts, "paired_selected_hosts": len(pairs), "paired_both_samples_hosts": len(common),
        "change_0p02_to_0p10": parts, "selection_aperture_effect_gate": material,
        "descriptive_inclusion_change_exceeds_0p01": inclusion_exceeds,
    }


def run():
    manifest = json.loads(MANIFEST.read_text())
    source_by_plate = {row["file"].split("-MAPS-", 1)[0].removeprefix("manga-"): row
                       for row in manifest["files"] if "-MAPS-" in row["file"]}
    provenances = {}
    statuses = {}
    episodes = {"seeing": [], "hard_edge": []}
    target_da = [phangs.angular_diameter_distance_mpc(z) for z in TARGETS]
    with np.load(BUNDLE, allow_pickle=False) as archive:
        for host in manifest["targets"]:
            plate = host["plateifu"]
            source = source_by_plate.get(plate)
            if source is None or "sha256" not in source:
                statuses[plate] = "native_source_not_pinned"
                continue
            path = INPUT / source["file"]
            if not path.is_file():
                statuses[plate] = "native_source_unavailable"
                continue
            planes = {key.split("__", 1)[1]: archive[key] for key in archive.files
                      if key.startswith(plate + "__")}
            if not planes:
                statuses[plate] = "archived_flux_planes_missing"
                continue
            offsets = native_map(path, source["sha256"], plate, planes["EMLINE_GFLUX"])
            provenances[plate] = source["sha256"]
            _cuts, flux, chosen = manga_measurements(planes)
            fitted, valid = fit_all(planes)
            old_da = phangs.angular_diameter_distance_mpc(host["z"])
            ratios = old_da / np.asarray(target_da)
            statuses[plate] = "native_verified"
            for name, capture in (("seeing", phangs.seeing_capture_fraction),
                                  ("hard_edge", phangs.geometric_capture_fraction)):
                record = evaluate_host(offsets, flux, chosen, fitted, valid, ratios, capture)
                if record is not None:
                    episodes[name].append(record)
    result = {
        "protocol": "P-0064", "assigned_hosts": len(manifest["targets"]),
        "verified_native_hosts": len(provenances),
        "source_status_counts": {reason: list(statuses.values()).count(reason)
                                 for reason in sorted(set(statuses.values()))},
        "archived_spaxels_sha256": digest(BUNDLE), "native_source_manifest_sha256": digest(MANIFEST),
        "target_redshifts": TARGETS,
    }
    if len(provenances) < MIN_NATIVE_MAPS:
        return {**result, "native_support_met": False}
    return {**result, "native_support_met": True,
            "results": {name: summary(items) for name, items in episodes.items()}}


def self_test():
    assert np.allclose(np.hypot([2.0], [1.0]), np.hypot([-1.0], [-2.0]))
    star_forming = np.array([[10, 4, 30, 2, 1, 1], [10, 4, 30, 2, 1, 1]])
    proxy = integrated_proxy(star_forming, np.ones(2))
    assert proxy is not None
    mixed = np.vstack([star_forming, [-1, -0.4, -3, -0.2, -0.1, -0.1]])
    assert abs(integrated_proxy(mixed, np.ones(3)) - proxy) < 1e-12
    assert integrated_proxy(mixed, np.array([0., 0, 1])) is None
    pixels = np.tile(star_forming[0], (36, 1))
    sky = np.vstack((np.linspace(-2, 2, len(pixels)), np.zeros(len(pixels))))
    good = np.ones(36, dtype=bool)
    rows = evaluate_host(sky, pixels[:, :4], good, pixels, good,
                         (1, .5, .25, .1), phangs.seeing_capture_fraction)
    assert rows is not None and abs(rows[0.02]["inclusion_term"]) < 1e-12
    assert abs(rows[0.10]["total"]) < 1e-12
    unavailable = dict(rows)
    unavailable[0.10] = {**unavailable[0.10], "inclusion_term": None}
    counts = summary([rows, unavailable])
    assert counts["paired_selected_hosts"] == 2 and counts["paired_both_samples_hosts"] == 1
    print("P-0064: seven synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path,
                        default=ROOT / ".git/asap-session-inputs/manga-aperture-transfer.json")
    args = parser.parse_args()
    self_test()
    if args.score:
        args.output.write_text(json.dumps(run(), indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
