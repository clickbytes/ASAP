"""P-0060 pairwise estimator transmission of a central remote dipole."""
import argparse
from collections import Counter
import hashlib
import json
from pathlib import Path

from astropy.io import fits
import numpy as np
from scipy.integrate import quad


ACT_PATH = Path(".git/asap-session-inputs/act-dr5-cluster-catalog-v1.1.fits")
FIXTURE_PATH = Path("results/radial-remote-dipole.json")
DIGESTS = {
    "act": "681ce30ee958dac2e9f91021dddbb067845e8346d0bf9c2bd6b95671b89ca189",
    "fixture": "66514a578ec9b46418643f61366481613576b428b7ff44e54b7552c5d2846b70",
}
BINS_MPC = np.arange(0, 301, 50)
SMOOTHINGS = (0, 0.01, 0.05)
NOISE_UK = 30.0
T0_UK = 2.7255e6
TAU = 0.001


def sky_unit(ra, dec):
    phi, lat = np.radians(ra), np.radians(dec)
    return np.column_stack((np.cos(lat) * np.cos(phi), np.cos(lat) * np.sin(phi), np.sin(lat)))


def flat_distance(z):
    value, _error = quad(lambda w: 1 / np.sqrt(0.3 * (1 + w)**3 + 0.7),
                         0, z, epsabs=1e-12, epsrel=1e-12)
    return 299792.458 / 70 * value


def pair_operator(chi, xyz, bins=BINS_MPC):
    operator = np.zeros((len(bins) - 1, len(chi)))
    denominator = np.zeros(len(bins) - 1)
    count = np.zeros(len(bins) - 1, dtype=int)
    for i, radius in enumerate(chi[:-1]):
        j = np.arange(i + 1, len(chi))
        cosine = np.clip(xyz[j] @ xyz[i], -1, 1)
        separation = np.sqrt(np.maximum(0, (radius-chi[j])**2 + 2 * radius * chi[j] * (1-cosine)))
        bin_id = np.searchsorted(bins, separation, side="right") - 1
        keep = (separation > 0) & (bin_id >= 0) & (bin_id < len(bins) - 1)
        j, b = j[keep], bin_id[keep]
        c = (radius-chi[j]) * (1+cosine[keep]) / (2 * separation[keep])
        np.add.at(operator[:, i], b, -c)
        np.add.at(operator, (b, j), c)
        np.add.at(denominator, b, c*c)
        np.add.at(count, b, 1)
    positive = denominator > 0
    return operator[positive] / denominator[positive, None], count, denominator, positive


def subtract_mean(z, sigma):
    if sigma <= 0:
        raise ValueError("use an identity operator when no smoothing is set")
    matrix = np.exp(-0.5 * ((z[:, None] - z[None, :]) / sigma) ** 2)
    normalized = matrix / matrix.sum(axis=1)[:, None]
    if not np.allclose(normalized.sum(axis=1), 1, rtol=0, atol=1e-12):
        raise ValueError("kernel normalization lost precision")
    return normalized


def noise_projection(operator, template):
    signal = operator @ template
    covariance = NOISE_UK**2 * (operator @ operator.T)
    values, vectors = np.linalg.eigh(covariance)
    retain = values > 1e-10 * values.max()
    projected = vectors[:, retain].T @ signal
    norm = float(np.sqrt(np.sum(projected**2 / values[retain])))
    return {"pair_temperature_uk": signal.tolist(), "joint_noise_norm": norm,
            "covariance_uk2": covariance.tolist(), "effective_rank": int(retain.sum())}


def load_design(path):
    with fits.open(path, memmap=True) as hdus:
        data = hdus[1].data
        names = [name.strip() for name in data["name"].astype(str)]
        frequency = Counter(names)
        unique = np.asarray([bool(name) and frequency[name] == 1 for name in names])
        z, ra, dec, m = [np.asarray(data[n], dtype=float)
                         for n in ("redshift", "RADeg", "decDeg", "M500cCal")]
        kind = np.char.strip(data["redshiftType"].astype(str))
        valid = (unique & (kind == "spec") & (z >= 0.1) & (z <= 1) & np.isfinite(m) & (m > 0)
                 & np.isfinite(ra) & (ra >= 0) & (ra < 360)
                 & np.isfinite(dec) & (dec >= -90) & (dec <= 90))
    return z[valid], sky_unit(ra[valid], dec[valid]), m[valid], {
        "native_rows": len(names), "unique_name_rows": int(unique.sum()),
        "eligible_spec_rows": int(valid.sum()),
    }


def report():
    for key, path in (("act", ACT_PATH), ("fixture", FIXTURE_PATH)):
        digest = hashlib.sha256(path.read_bytes()).hexdigest()
        if digest != DIGESTS[key]:
            raise ValueError(f"{key} input does not match the pinned digest")
    z, xyz, mass, counts = load_design(ACT_PATH)
    if len(z) < 2:
        raise ValueError("insufficient cluster design support")
    chi = np.asarray([flat_distance(zi) for zi in z])
    operator, n_pairs, denominator, keep_bins = pair_operator(chi, xyz)
    if not len(operator):
        raise ValueError("no nonzero pair weights in the declared separation bins")
    smoothers = {sigma: subtract_mean(z, sigma) for sigma in SMOOTHINGS if sigma > 0}
    filtered_operators = {0: operator, **{
        sigma: operator - operator @ smooth for sigma, smooth in smoothers.items()
    }}
    fixture = json.loads(FIXTURE_PATH.read_text())["nonuniform_fixture"]["scatterer_results"]
    out = []
    for seed in (0.01, 0.02):
        rows = sorted((row for row in fixture if row["seed_scale_factor"] == seed),
                      key=lambda x: x["redshift"])
        knots = np.asarray([row["redshift"] for row in rows])
        if z.min() < knots.min() or z.max() > knots.max():
            raise ValueError("fixture interpolation would extrapolate")
        a1 = np.interp(z, knots, [row["angular_runs"]["nodes_24_strict"]["dipole_coefficient"]
                                for row in rows])
        for depth_name, depth in (("fixed", np.full(len(z), TAU)), ("mass_power_one_third", TAU*(mass/3)**(1/3))):
            template = T0_UK * depth * a1
            cases = {}
            for sigma, op in filtered_operators.items():
                residual = template - smoothers[sigma] @ template if sigma else template
                cases[str(sigma)] = {
                    "cluster_rms_uk": float(np.sqrt(np.mean(residual**2))), **noise_projection(op, template)
                }
                base = cases["0"]["joint_noise_norm"]
                cases[str(sigma)]["pair_space_norm_fraction_retained"] = (
                    cases[str(sigma)]["joint_noise_norm"] / base if base > 0 else None)
            out.append({"seed_scale_factor": seed, "optical_depth_scenario": depth_name,
                        "smoothing_by_sigma_z": cases})
    return {"protocol": "P-0060", "source_sha256": DIGESTS, "cluster_counts": counts,
            "assumed_independent_noise_uk": NOISE_UK,
            "separation_edges_mpc": BINS_MPC.tolist(), "retained_pair_bins": keep_bins.tolist(),
            "pair_counts": n_pairs.tolist(), "geometry_weight_square_sums": denominator.tolist(),
            "designs": out,
            "fixed_depth_sigma_0p01_reduces_pair_norm_by_75pct_at_both_slices": all(
                row["smoothing_by_sigma_z"]["0.01"]["pair_space_norm_fraction_retained"] <= 0.25
                for row in out if row["optical_depth_scenario"] == "fixed"
            )}


def self_test():
    chi = np.array([100., 110., 130., 190.])
    xyz = sky_unit(np.zeros(4), np.zeros(4))
    op, n, denom, _ = pair_operator(chi, xyz, bins=np.array([0, 100]))
    temp = np.array([1., 3., 6., 12.])
    brute = sum(temp[i] - temp[j] for i in range(4) for j in range(i+1, 4)) / 6
    assert n.tolist() == [6] and denom.tolist() == [6]
    np.testing.assert_allclose(op @ temp, [brute])
    np.testing.assert_allclose(op @ np.ones(4), 0, atol=1e-12)
    rev, *_ = pair_operator(chi[::-1], xyz[::-1], bins=np.array([0, 100]))
    np.testing.assert_allclose(rev @ temp[::-1], op @ temp)
    smooth = subtract_mean(np.asarray([0.1, 0.3, 0.5, 0.7]), 0.05)
    np.testing.assert_allclose(smooth @ np.ones(4), 1)
    rng = np.random.default_rng(411)
    error = rng.normal(0, NOISE_UK, (4, 40000))
    transformed = op - op @ smooth
    calculated = noise_projection(transformed, temp)
    np.testing.assert_allclose(np.var(transformed @ error), calculated["covariance_uk2"][0][0], rtol=0.025)
    assert calculated["effective_rank"] == 1
    print("P-0060: seven synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path,
                        default=Path(".git/asap-session-inputs/act-pairwise-radial-response.json"))
    args = parser.parse_args()
    self_test()
    if args.score:
        args.output.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n",
                               encoding="utf-8")


if __name__ == "__main__":
    main()
