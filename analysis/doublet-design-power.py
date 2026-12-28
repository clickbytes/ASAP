"""P-0057 prospective equivalence and directional interval power."""
import argparse
import json
from math import sqrt
from pathlib import Path

from scipy.integrate import quad
from scipy.stats import chi2, nct, norm, t


MARGIN = 500
SCALES = (1700, 2000, 2500)
SAMPLE_SIZES = (20, 50, 100, 125, 170, 250, 400)
EFFECTS = (0, 250, 500, 750, 1000)


def interval_power(mean, standard_error, df):
    critical = t.ppf(0.975, df)
    boundary = MARGIN / standard_error
    shift = mean / standard_error

    def half_width(quantile):
        return critical * sqrt(chi2.ppf(quantile, df) / df)

    def equivalent(quantile):
        span = boundary - half_width(quantile)
        if span <= 0:
            return 0.0
        return float(norm.cdf(span - shift) - norm.cdf(-span - shift))

    def positive(quantile):
        return float(norm.sf(boundary + half_width(quantile) - shift))

    kink = float(chi2.cdf((boundary / critical)**2 * df, df))
    equivalence = quad(equivalent, 0, kink, epsabs=1e-8, epsrel=1e-8)[0] if kink else 0
    direction = quad(positive, 0, 1, epsabs=1e-8, epsrel=1e-8)[0]
    return {"equivalence": float(equivalence), "positive_discrepancy": float(direction),
            "median_half_width_ppm": float(standard_error * half_width(0.5))}


def iid_power(n, sigma, mean):
    return interval_power(mean, sigma / sqrt(n), n - 1)


def min_size(sigma, mean, event):
    lo, hi = 20, 1000
    if iid_power(hi, sigma, mean)[event] < 0.8:
        return None
    while lo < hi:
        mid = (lo + hi) // 2
        if iid_power(mid, sigma, mean)[event] < 0.8:
            lo = mid + 1
        else:
            hi = mid
    if lo > 20:
        assert iid_power(lo - 1, sigma, mean)[event] < 0.8
    return lo


def clustered(sigma, clusters, pairs_per_cluster, rho):
    pairs = clusters * pairs_per_cluster
    standard_error = sigma * sqrt((1 + (pairs_per_cluster - 1) * rho) / pairs)
    return {
        "sigma_ppm": sigma, "clusters": clusters, "pairs": pairs, "pairs_per_cluster": pairs_per_cluster,
        "rho": rho, "equivalence_at_zero": interval_power(0, standard_error, clusters - 1),
        "positive_discrepancy_at_1000": interval_power(1000, standard_error, clusters - 1),
    }


def report():
    return {
        "protocol": "P-0057",
        "scope": "iid normal exact design and equal-size single clustering sensitivity",
        "margin_ppm": MARGIN,
        "iid_grid": [
            {"sigma_ppm": sigma, "pairs": n, "true_effect_ppm": mean, **iid_power(n, sigma, mean)}
            for sigma in SCALES for n in SAMPLE_SIZES for mean in EFFECTS
        ],
        "minimum_iid_pairs_for_80pct_power": [
            {"sigma_ppm": sigma, "equivalence_true_zero": min_size(sigma, 0, "equivalence"),
             "positive_true_750": min_size(sigma, 750, "positive_discrepancy"),
             "positive_true_1000": min_size(sigma, 1000, "positive_discrepancy")}
            for sigma in SCALES
        ],
        "clustered_equal_size_sensitivity": [
            {"budget_type": budget, **clustered(sigma, n, m, rho)}
            for sigma in SCALES for m in (2, 4) for rho in (0.25, 0.5)
            for budget, n in (("fixed_clusters", 125), ("nearest_pair_budget", round(125 / m)))
        ],
    }


def self_test():
    assert iid_power(125, 1700, 0)["equivalence"] > iid_power(50, 1700, 0)["equivalence"]
    assert abs(iid_power(125, 1700, 250)["equivalence"]
               - iid_power(125, 1700, -250)["equivalence"]) < 1e-10
    assert abs(iid_power(125, 1700, 500)["positive_discrepancy"] - 0.025) < 1e-8
    expected = 1 - nct.cdf(t.ppf(0.975, 124), 124, (1000 - MARGIN) / (1700 / sqrt(125)))
    assert abs(iid_power(125, 1700, 1000)["positive_discrepancy"] - expected) < 1e-8
    z = norm.ppf(0.975)
    limit = 2 * norm.cdf(MARGIN / 150 - z) - 1
    assert abs(interval_power(0, 150, 1000000)["equivalence"] - limit) < 2e-6
    assert clustered(1700, 125, 4, .5)["equivalence_at_zero"]["equivalence"] > (
        clustered(1700, 31, 4, .5)["equivalence_at_zero"]["equivalence"])
    print("P-0057: six statistical checks pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path,
                        default=Path(".git/asap-session-inputs/doublet-design-power.json"))
    args = parser.parse_args()
    self_test()
    if args.score:
        args.output.write_text(json.dumps(report(), indent=2, allow_nan=False) + "\n",
                               encoding="utf-8")


if __name__ == "__main__":
    main()
