"""P-0037 SDSS and DESI [O III] same-source measurement comparison."""

import argparse
from collections import Counter
import hashlib
import io
import json
import math
from pathlib import Path
import time
from zipfile import ZipFile

from astropy.coordinates import SkyCoord
from astropy.io import fits
import numpy as np
from scipy.optimize import least_squares
from scipy.stats import t as student_t


ROOT = Path(__file__).resolve().parents[1]
SDSS = ROOT / "results" / "sdss-sky" / "sdss-replay.zip"
INPUTS = ROOT / ".git" / "asap-session-inputs"
CENTERS = np.array([4960.295, 5008.239])
API = "https://astrosparcl.datalab.noirlab.edu/api"


def source_digest(path):
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


def discover(destination):
    import requests

    previous = json.loads(destination.read_text(encoding="utf-8")) if destination.exists() else []
    completed = {row["sdss"]: row for row in previous if "error" not in row}
    out = []
    with ZipFile(SDSS) as archive, requests.Session() as session:
        for name in archive.namelist():
            if not name.endswith(".fits"):
                continue
            if name in completed:
                out.append(completed[name])
                continue
            with fits.open(io.BytesIO(archive.read(name))) as source:
                header = source[0].header
                ra, dec = float(header["PLUG_RA"]), float(header["PLUG_DEC"])
                z = float(source["SPECOBJ"].data[0]["Z"])
            row = {"sdss": name, "ra": ra, "dec": dec, "z": z}
            radius = 0.003
            payload = {
                "outfields": ["sparcl_id", "ra", "dec", "redshift", "redshift_warning", "specprimary", "spectype", "targetid"],
                "search": [["data_release", "DESI-DR1"], ["ra", ra-radius, ra+radius], ["dec", dec-radius, dec+radius]],
            }
            try:
                response = session.post(f"{API}/find/", params={"limit": 30}, json=payload, timeout=(5, 15))
                if response.status_code == 429:
                    time.sleep(60)
                response.raise_for_status()
                row["candidates"] = response.json()[1:]
            except (requests.RequestException, ValueError) as error:
                row["error"] = str(error)
            out.append(row)
            time.sleep(1)
    destination.write_text(json.dumps(out, indent=2, allow_nan=False), encoding="utf-8")
    _, counts = select_matches(out)
    return {"discovery_counts": counts, "sha256": source_digest(destination)}


def select_matches(metadata):
    matches = []
    counts = Counter({key: 0 for key in ("query_error", "none", "ambiguous_desi", "ambiguous_sdss", "matched")})
    for row in metadata:
        if "error" in row:
            counts["query_error"] += 1
            continue
        if len(row["candidates"]) >= 30:
            counts["query_truncated"] += 1
            continue
        if not 0.003 < row["ra"] < 359.997 or 0.003 * math.cos(math.radians(row["dec"])) <= 1.5 / 3600:
            counts["query_window_unsupported"] += 1
            continue
        point = SkyCoord(row["ra"], row["dec"], unit="deg")
        candidates = [
            source for source in row["candidates"]
            if source.get("_dr") == "DESI-DR1" and source.get("specprimary") is True
            and source.get("redshift_warning") == 0 and source.get("spectype") == "GALAXY"
            and source.get("targetid") is not None
            and source.get("redshift") is not None and abs(source["redshift"] - row["z"]) <= 0.001
            and point.separation(SkyCoord(source["ra"], source["dec"], unit="deg")).arcsec <= 1.5
        ]
        if len(candidates) != 1:
            counts["none" if not candidates else "ambiguous_desi"] += 1
            continue
        matches.append((row, candidates[0]))
    ids = Counter(source["sparcl_id"] for _, source in matches)
    targets = Counter(str(source["targetid"]) for _, source in matches)
    unique = [
        (row, source) for row, source in matches
        if ids[source["sparcl_id"]] == targets[str(source["targetid"])] == 1
    ]
    counts["ambiguous_sdss"] = len(matches) - len(unique)
    counts["matched"] = len(unique)
    return unique, counts


def download(metadata_path, destination):
    import requests

    matches, counts = select_matches(json.loads(metadata_path.read_text(encoding="utf-8")))
    request_parameters = {
        "format": "json",
        "dataset_list": "DESI-DR1",
        "include": "sparcl_id,specid,wavelength,flux,ivar,mask",
    }
    ids = [source["sparcl_id"] for _, source in matches]
    response = requests.post(f"{API}/spectras/", params=request_parameters, json=ids, timeout=(10, 60))
    response.raise_for_status()
    result = response.json()
    if not isinstance(result, list) or not result:
        raise ValueError("unexpected SPARCL response structure")
    destination.write_bytes(response.content)
    return {"discovery_counts": counts, "retrieved": len(result) - 1, "sha256": source_digest(destination)}


def fit_line(rest_wave, flux, inverse_variance, mask, reference):
    shifted = rest_wave - reference
    valid = (np.abs(shifted) <= 12) & np.isfinite(flux) & np.isfinite(inverse_variance) & (inverse_variance > 0) & (mask == 0)
    x, observed, weight = shifted[valid], flux[valid], np.sqrt(inverse_variance[valid])
    if len(x) < 7:
        return None, "insufficient_pixels"
    continuum = np.median(observed)
    nearest = np.argsort(np.abs(x))[:3]
    amplitude = max(float(np.max(observed[nearest]) - continuum), 1e-8)

    def residual(parameters):
        level, slope, peak, shift, width = parameters
        fitted = level + slope * x + peak * np.exp(-0.5 * ((x - shift) / width)**2)
        return weight * (fitted - observed)

    result = least_squares(
        residual, [continuum, 0, amplitude, 0, 1.3],
        bounds=([-np.inf, -np.inf, 0, -3, 0.3], [np.inf, np.inf, np.inf, 3, 6]),
    )
    if not result.success or result.active_mask[2:].any():
        return None, "failed_or_bound_fit"
    if np.linalg.matrix_rank(result.jac) < len(result.x):
        return None, "rank_deficient_fit"
    variance = np.linalg.inv(result.jac.T @ result.jac)[2, 2]
    if variance <= 0 or result.x[2] / np.sqrt(variance) < 10:
        return None, "line_support_below_10"
    return reference + result.x[3], None


def spacing(wave, flux, ivar, mask, redshift):
    arrays = [np.asarray(values) for values in (wave, flux, ivar, mask)]
    if any(values.ndim != 1 or values.shape != arrays[0].shape for values in arrays):
        return None, "invalid_pixel_shape"
    order = np.argsort(arrays[0])
    rest, flux, ivar, mask = [values[order] for values in arrays]
    if len(rest) < 7 or not np.isfinite(rest).all() or np.any(np.diff(rest) <= 0):
        return None, "invalid_wavelength"
    rest = rest / (1 + redshift)
    measured = []
    for index, reference in enumerate(CENTERS, 1):
        center, problem = fit_line(rest, flux, ivar, mask, reference)
        if problem:
            return None, f"line_{index}_{problem}"
        measured.append(center)
    ratio = (measured[1] - measured[0]) / (measured[1] + measured[0])
    lab_ratio = (CENTERS[1] - CENTERS[0]) / sum(CENTERS)
    return 1e6 * (ratio / lab_ratio - 1), None


def paired_summary(pairs):
    values = np.asarray([pair[0] for pair in pairs], dtype=float).reshape(-1, 2)
    plates = np.asarray([pair[1] for pair in pairs])
    clusters = np.unique(plates)
    result = {"pairs": len(values), "plates": len(clusters)}
    if not len(values):
        return result | {"decision": "insufficient_support"}
    differences = values[:, 1] - values[:, 0]
    mean = np.mean(differences)
    result.update({
        "mean_offsets_ppm": dict(zip(("sdss", "desi"), np.mean(values, axis=0).tolist())),
        "mean_desi_minus_sdss_ppm": float(mean),
        "median_desi_minus_sdss_ppm": float(np.median(differences)),
        "quartiles_desi_minus_sdss_ppm": np.quantile(differences, [0.25, 0.75]).tolist(),
    })
    if len(values) < 20 or len(clusters) < 10:
        return result | {"decision": "insufficient_support"}
    residual_sums = [np.sum(differences[plates == cluster] - mean) for cluster in clusters]
    error = np.sqrt(len(clusters) / (len(clusters) - 1) * (np.asarray(residual_sums) ** 2).sum()) / len(values)
    half_width = student_t.ppf(0.975, df=len(clusters) - 1) * error
    low, high = float(mean - half_width), float(mean + half_width)
    result["plate_cluster_interval_ppm"] = [low, high]
    if low > 500 or high < -500:
        return result | {"decision": "directional_discrepancy"}
    if low >= -500 and high <= 500:
        return result | {"decision": "within_equivalence_band"}
    return result | {"decision": "unresolved_discrepancy"}


def score(metadata_path, spectrum_path):
    metadata = json.loads(metadata_path.read_text(encoding="utf-8"))
    matches, counts = select_matches(metadata)
    response = json.loads(spectrum_path.read_text(encoding="utf-8"))
    returned = response[1:]
    spectra = {record["sparcl_id"]: record for record in returned}
    if len(spectra) != len(returned):
        raise ValueError("SPARCL returned repeated spectrum UUIDs")
    pairs = []
    failures = Counter()
    with ZipFile(SDSS) as archive:
        for row, source in matches:
            record = spectra.get(source["sparcl_id"])
            if record is None:
                failures["desi_not_retrieved"] += 1
                continue
            with fits.open(io.BytesIO(archive.read(row["sdss"]))) as hdus:
                plate = int(hdus[0].header["PLATEID"])
                pixels = hdus["COADD"].data
                sdss = spacing(10.0 ** pixels["loglam"].astype(float), pixels["flux"], pixels["ivar"], pixels["or_mask"], row["z"])
            desi = spacing(record["wavelength"], record["flux"], record["ivar"], record["mask"], row["z"])
            failed = [(instrument, reason) for instrument, (_, reason) in (("sdss", sdss), ("desi", desi)) if reason]
            if failed:
                failures.update(f"{instrument}:{reason}" for instrument, reason in failed)
            else:
                pairs.append(((sdss[0], desi[0]), plate))
    return {
        "protocol": "P-0037",
        "metadata_rows": len(metadata),
        "selection_counts": dict(counts),
        "matched_spectra_retrieved": len(spectra),
        "wavelength_conventions": "DESI DR1 vacuum barycentric BRZ coadd; SDSS archived vacuum log wavelength",
        "response_header_keys": sorted(response[0]),
        "instrument_exclusions_nonexclusive": dict(failures),
        "summary": paired_summary(pairs),
        "source_sha256": {path.name: source_digest(path) for path in (SDSS, metadata_path, spectrum_path)},
    }


def self_test():
    z = 0.13
    midpoint = CENTERS.mean()
    for step in (0.8, 1.1):
        wave = np.arange(4935, 5030, step)
        for factor in (1, 1.001):
            positions = midpoint + factor * (CENTERS - midpoint)
            flux = 2 + 0.01 * (wave - midpoint)
            for center, peak in zip(positions, (8, 24)):
                flux += peak * np.exp(-0.5 * ((wave - center) / 1.4)**2)
            mask = (np.arange(len(wave)) % 11 == 0).astype(int)
            value, error = spacing((1 + z) * wave, flux, np.full(len(wave), 25), mask, z)
            assert error is None and abs(value - 1e6 * (factor - 1)) < 1e-5
    pairs = [((0, 1000), index % 10) for index in range(20)]
    assert paired_summary(pairs)["decision"] == "directional_discrepancy"
    assert paired_summary(pairs[:10])["decision"] == "insufficient_support"
    assert paired_summary([((0, 0), index % 10) for index in range(20)])["decision"] == "within_equivalence_band"
    wave = np.arange(4935, 5030, 0.8)
    flux = 2 + sum(15 * np.exp(-0.5 * ((wave - center) / 1.4)**2) for center in CENTERS)
    value, error = spacing(1.0001 * wave, flux, np.full(len(wave), 25), np.zeros(len(wave)), 0)
    assert error is None and abs(value) < 1e-6
    target = {"_dr": "DESI-DR1", "specprimary": True, "redshift_warning": 0, "spectype": "GALAXY",
              "targetid": 21, "sparcl_id": "id-1", "ra": 40.0, "dec": 1.0, "redshift": 0.1}
    row = {"ra": 40.0, "dec": 1.0, "z": 0.1, "candidates": [target]}
    assert select_matches([row])[1]["matched"] == 1
    assert select_matches([row | {"candidates": [target, target | {"sparcl_id": "id-2"}]}])[1]["ambiguous_desi"] == 1
    assert select_matches([row, row | {"candidates": [target | {"sparcl_id": "id-2"}]}])[1]["ambiguous_sdss"] == 2
    return {"synthetic_checks": 11, "real_pixels_opened": False}


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--self-test", action="store_true")
    mode.add_argument("--discover", action="store_true")
    mode.add_argument("--download", action="store_true")
    parser.add_argument("--metadata", type=Path, default=INPUTS / "desi-sdss-replay-match-candidates.json")
    parser.add_argument("--spectra", type=Path, default=INPUTS / "desi-sdss-replay-spectra.json")
    arguments = parser.parse_args()
    if arguments.self_test:
        report = self_test()
    elif arguments.discover:
        report = discover(arguments.metadata)
    elif arguments.download:
        report = download(arguments.metadata, arguments.spectra)
    else:
        report = score(arguments.metadata, arguments.spectra)
    print(json.dumps(report, indent=2, allow_nan=False))
