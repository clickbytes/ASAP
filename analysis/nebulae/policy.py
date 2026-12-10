"""Batch independent replay episodes; every choice uses previously revealed fields."""

import hashlib

import numpy as np

from catalog import distortion, influence_gradient

REPEATS = 100
POWERS = (0.0, 0.5, 1.0)
BUDGETS = (0.25, 0.50, 0.75)


def random_stream(host, width, n, repeats=REPEATS):
    seed = int.from_bytes(hashlib.sha256(f"27062/{host}/{width}".encode()).digest()[:8], "big")
    rng = np.random.default_rng(seed)
    return rng.random((repeats, n)).argsort(axis=1), rng.random((2, repeats, n))


def variance_estimate(count, sums, products, grad):
    """Regularized within-stratum sample variance of linearized field contributions."""
    first = np.einsum("rsk,rk->rs", sums, grad)
    second = np.einsum("rskl,rk,rl->rs", products, grad, grad)
    ss = np.maximum(0, second - first**2 / count)
    df = count - 1
    pooled = ss.sum(axis=1) / np.maximum(df.sum(axis=1), 1)
    # No within-stratum differences exist immediately after the three pilot visits.
    pooled = np.where(pooled > 0, pooled, 1.0)
    return (ss + 2 * pooled[:, None]) / (df + 2)


def relative_scatter(scatter):
    mean = scatter.mean(axis=-1, keepdims=True)
    return np.divide(scatter, mean, out=np.ones_like(scatter), where=np.isfinite(mean) & (mean > 0))


def replay(fields, permutation, draws, mode, power=0.0, predictions=None, known_variances=None):
    values, strata = fields.totals, fields.strata
    r, n = permutation.shape
    rows = np.arange(r)
    if mode == "uniform":
        estimates = distortion(np.cumsum(values[permutation], axis=1))
        p = np.broadcast_to(1 / np.arange(n, 0, -1), (r, n)).copy()
        return permutation.copy(), p, estimates

    sizes = np.bincount(strata, minlength=3)
    if min(sizes) == 0:
        raise ValueError("A radial stratum has no field")
    # Each row carries an independent, uniformly randomized ordering in each stratum.
    queues = np.zeros((r, 3, max(sizes)), dtype=int)
    for h, size in enumerate(sizes):
        queues[:, h, :size] = permutation[strata[permutation] == h].reshape(r, size)
    count = np.zeros((r, 3), dtype=int)
    sums = np.zeros((r, 3, 5))
    raw_sums = np.zeros_like(sums) if predictions is not None else None
    products = np.zeros((r, 3, 5, 5))
    sequence = np.empty((r, n), dtype=int)
    probability = np.empty((r, n))
    estimate = np.full((r, n), np.nan)
    total = np.zeros((r, 5))

    for t in range(n):
        left = sizes - count
        if t < 3:
            h = np.full(r, t)
            p_stratum = np.ones(r)
        else:
            priority = sizes**2 / (count * (count + 1))
            if mode == "imaging_only":
                priority *= known_variances
            if mode == "adaptive" and power > 0:
                scatter = variance_estimate(count, sums, products, influence_gradient(total))
                priority *= scatter**power
            if mode == "image_feedback":
                scatter = variance_estimate(count, sums, products, influence_gradient(total))
                priority *= (1 - power) * relative_scatter(
                    known_variances
                ) + power * relative_scatter(scatter)
            best = np.where(left > 0, priority, -np.inf).argmax(axis=1)
            if mode in ("adaptive", "imaging_only", "image_feedback"):
                exploratory = (draws[1, :, t, None] * (n - t) >= np.cumsum(left, axis=1)).sum(
                    axis=1
                )
                h = np.where(draws[0, :, t] < 0.1, exploratory, best)
                p_stratum = 0.1 * left[rows, h] / (n - t) + 0.9 * (h == best)
            else:
                h = best
                p_stratum = np.ones(r)

        chosen = queues[rows, h, count[rows, h]]
        sequence[:, t] = chosen
        probability[:, t] = p_stratum / left[rows, h]
        # Hidden field contents first enter here, after the action probability is fixed.
        revealed = values[chosen]
        residual = revealed if predictions is None else revealed - predictions[chosen]
        sums[rows, h] += residual
        if raw_sums is not None:
            raw_sums[rows, h] += revealed
        if (mode == "adaptive" and power > 0) or mode == "image_feedback":
            products[rows, h] += residual[:, :, None] * residual[:, None, :]
        count[rows, h] += 1
        if t >= 2:
            total = (sums * (sizes / count)[:, :, None]).sum(axis=1)
            if predictions is not None:
                total += predictions.sum(axis=0)
                bad = ~np.isfinite(distortion(total))
                if bad.any():
                    total[bad] = (raw_sums[bad] * (sizes / count[bad])[:, :, None]).sum(axis=1)
            estimate[:, t] = distortion(total)
    return sequence, probability, estimate


def run_host(host, width, fields, reference):
    n = len(fields.strata)
    perm, draws = random_stream(host, width, n)
    costs = np.maximum(3, np.ceil(n * np.asarray(BUDGETS)).astype(int))
    metadata = dict(
        fields=n,
        regions=int(fields.eligible.sum()),
        reference=float(reference),
        costs=costs.tolist(),
        empty_spectral_fields=int((fields.eligible == 0).sum()),
    )
    traces, errors = {}, {}
    for name in ("uniform", "stratified", "power0", "power0.5", "power1"):
        adaptive = name.startswith("power")
        power = float(name[5:]) if adaptive else 0
        seq, p, est = replay(fields, perm, draws, "adaptive" if adaptive else name, power)
        assert np.all(np.sort(seq, axis=1) == np.arange(n))
        assert np.all((p > 0) & (p <= 1))
        np.testing.assert_allclose(est[:, -1], reference, rtol=0, atol=1e-10)
        traces[name + "_fields"] = seq.astype(np.int16)
        traces[name + "_conditional_p"] = p
        traces[name + "_D"] = est
        errors[name] = est[:, costs - 1] - reference
    return metadata, traces, errors


def bootstrap_hosts(n, *, seed=27061):
    return np.random.default_rng(seed).integers(n, size=(10000, n))


def crossfit(host_errors, metadata):
    """Select the variance power on other galaxies; return held-host signed errors."""
    result, chosen_errors = {}, {}
    names = sorted(host_errors)
    for host in names:
        others = [h for h in names if h != host]
        powers = ["power0", "power0.5", "power1"]
        training = [
            np.mean([np.nanmean(np.abs(host_errors[h][a][:, 1])) for h in others]) for a in powers
        ]
        chosen = powers[int(np.argmin(training))]
        e = host_errors[host]
        chosen_errors[host] = dict(
            uniform=e["uniform"], stratified=e["stratified"], adaptive=e[chosen]
        )
        result[host] = dict(
            **metadata[host],
            selected_power=float(chosen[5:]),
            other_host_training_mae=dict(zip(powers, training)),
            metrics={},
        )
        for arm, values in chosen_errors[host].items():
            result[host]["metrics"][arm] = dict(
                mae=np.nanmean(np.abs(values), axis=0).tolist(),
                signed_error=np.nanmean(values, axis=0).tolist(),
                valid=np.isfinite(values).sum(axis=0).tolist(),
            )
    report = {}
    idx = bootstrap_hosts(len(names))
    for b, fraction in enumerate(BUDGETS):
        arms = ("uniform", "stratified", "adaptive")
        rates = {
            a: np.mean([result[h]["metrics"][a]["valid"][b] / REPEATS for h in names]) for a in arms
        }
        means = {a: np.array([result[h]["metrics"][a]["mae"][b] for h in names]) for a in arms}
        delta = means["stratified"] - means["adaptive"]
        ci = np.quantile(delta[idx].mean(axis=1), [0.025, 0.975])
        report[str(fraction)] = dict(
            host_mean_mae={a: float(v.mean()) for a, v in means.items()},
            valid_fraction=rates,
            stratified_minus_adaptive=float(delta.mean()),
            ci95=ci.tolist(),
            adaptive_host_wins=int((delta > 0).sum()),
            hosts=len(names),
            primary_gate=(
                "inconclusive-validity"
                if min(rates.values()) < 0.95
                else "advantage"
                if ci[0] > 0
                else "disadvantage"
                if ci[1] < 0
                else "unresolved"
            ),
        )
    return result, report, chosen_errors
