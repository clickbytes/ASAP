"""Post hoc baselines for the P-0010/P-0011 field-selection replay (exploratory).

Own implementation from the protocol prose; reads only committed files in results/nebulae.
"""
import json

import numpy as np

BLOCKS = ("holdout", "feedback")  # P-0010 cohort, P-0011 fresh cohort
FRACTIONS = (0.25, 0.5, 0.75)
SLOPE = 0.214


def load_fields(root, block):
    path = root / "results" / "nebulae" / block / "legacy-fields.json"
    hosts = json.loads(path.read_bytes())["hosts"]
    out = {}
    for name, v in hosts.items():
        h = {k: np.array(v[k], float) for k in
             ("area", "r_light", "shuffled_r", "statistics", "radius", "eligible")}
        h["stratum"] = np.array(v["stratum"], int)
        h["xy"] = np.array(v["field_xy"], int)
        h["D"] = v["D"]
        out[name] = h
    return out


def merge_fields(v):
    """2 x 2 blocks of 8-spaxel fields. The merged radius (area-weighted) is an approximation."""
    key, cell = np.unique(v["xy"] // 2, axis=0, return_inverse=True)
    n = len(key)

    def add(x):
        return np.bincount(cell, weights=x, minlength=n)

    radius = add(v["radius"] * v["area"]) / add(v["area"])
    stratum = np.empty(n, int)
    for k, group in enumerate(np.array_split(np.argsort(radius, kind="stable"), 3)):
        stratum[group] = k
    out = {k: add(v[k]) for k in ("area", "r_light", "shuffled_r", "eligible")}
    out["statistics"] = np.column_stack([add(v["statistics"][:, j]) for j in range(5)])
    out.update(radius=radius, stratum=stratum, D=v["D"], xy=key)
    return out


def d_original(t):
    """Halpha-weighted reference, O3N2. t = Hb, [OIII], Ha, [NII], sum(-slope Ha q)."""
    hb, o3, ha, n2, c = t
    if not (hb > 0 and o3 > 0 and ha > 0 and n2 > 0):
        return np.nan
    q = np.log10((o3 / hb) / (n2 / ha))
    return -SLOPE * q - c / ha if -1.1 < q < 1.7 else np.nan


def budgets(n):
    return [max(3, int(np.ceil(f * n))) for f in FRACTIONS]


def fixed_scatter(x, strata):
    groups = [x[strata == h] for h in range(3)]
    ss = np.array([((g - g.mean()) ** 2).sum() if len(g) else 0.0 for g in groups])
    dof = np.array([max(len(g) - 1, 0) for g in groups])
    pooled = ss.sum() / max(dof.sum(), 1) or 1.0
    return (ss + 2 * pooled) / (dof + 2)


def order(strata, rng, priority_scale=None, eps=0.1, rule="neyman"):
    """Full visit order. priority_scale None: proportional radial (no exploration)."""
    size = np.bincount(strata, minlength=3)
    queue = [list(rng.permutation(np.flatnonzero(strata == h))) for h in range(3)]
    n = np.zeros(3, int)
    out = []
    for h in range(3):
        if queue[h]:
            out.append(queue[h].pop())
            n[h] += 1
    while len(out) < len(strata):
        open_ = [h for h in range(3) if queue[h]]
        if rule == "min_fraction":
            h = min(open_, key=lambda h: (n[h] / size[h], rng.random()))
        elif priority_scale is not None and rng.random() < eps:
            left = np.array([len(queue[h]) for h in open_])
            h = open_[rng.choice(len(open_), p=left / left.sum())]
        else:
            scale = np.ones(3) if priority_scale is None else priority_scale
            h = max(open_, key=lambda h: size[h] ** 2 * scale[h] / (n[h] * (n[h] + 1)))
        out.append(queue[h].pop())
        n[h] += 1
    return np.array(out)


def expand(stats, strata, sel):
    """Stratum-expanded totals."""
    total = np.zeros(stats.shape[1])
    for h in range(3):
        m = sel[strata[sel] == h]
        size = (strata == h).sum()
        if len(m):
            total += size / len(m) * stats[m].sum(0)
        elif size:
            return np.full(stats.shape[1], np.nan)
    return total


def inclusion(x, k):
    x = np.maximum(x, 1e-12)
    p = np.zeros(len(x))
    certain = np.zeros(len(x), bool)
    while True:
        p[~certain] = (k - certain.sum()) * x[~certain] / x[~certain].sum()
        new = ~certain & (p >= 1)
        if not new.any():
            break
        certain |= new
    p[certain] = 1
    return p


def systematic_pps(x, k, rng):
    p = inclusion(x, k)
    o = rng.permutation(len(x))
    edges = np.r_[0, np.cumsum(p[o])]
    idx = np.searchsorted(edges, rng.random() + np.arange(k), side="right") - 1
    return o[np.clip(idx, 0, len(x) - 1)], p


def regression_cv(stats, x, strata, sel):
    """Stratum expansion plus a regression (control variate) correction on known r light."""
    w = np.zeros(len(sel))
    for h in range(3):
        m = strata[sel] == h
        if m.any():
            w[m] = (strata == h).sum() / m.sum()
        elif (strata == h).any():
            return np.full(stats.shape[1], np.nan)
    xs, t = x[sel], stats[sel]
    dx = xs - np.average(xs, weights=w)
    den = (w * dx * dx).sum()
    beta = (w * dx) @ t / den if den > 0 else np.zeros(stats.shape[1])
    return w @ t + beta * (x.sum() - w @ xs)


class Host:
    """All policies for one galaxy. select(name, rep, n) -> (fields, function: stats -> totals)."""

    def __init__(self, v, seed):
        self.v, self.seed = v, seed
        s, r, a = v["stratum"], v["r_light"], v["area"]
        n = len(s)
        self.scatter = {
            "area": fixed_scatter(a, s), "r": fixed_scatter(r, s),
            "shuffled": fixed_scatter(v["shuffled_r"], s), "surf": fixed_scatter(r / a, s),
            "total_r": np.array([r[s == h].mean() ** 2 for h in range(3)]),
            "mean_surf": np.array([(r / a)[s == h].mean() ** 2 for h in range(3)]),
        }
        self.r_stratum = np.empty(n, int)
        for h, g in enumerate(np.array_split(np.argsort(r, kind="stable"), 3)):
            self.r_stratum[g] = h
        self.r_scatter_rs = fixed_scatter(r, self.r_stratum)
        self.ranked = {
            "top_r": np.argsort(-r, kind="stable"),
            "top_area": np.argsort(-a, kind="stable"),
            "top_halpha_eligible_oracle": np.argsort(-v["statistics"][:, 2], kind="stable"),
            "most_central": np.argsort(v["radius"], kind="stable"),
        }
        self.cache = {}

    def _order(self, key, rep, **kw):
        k = (key, rep)
        if k not in self.cache:
            stream = {"radial": 1, "rstrata": 8, "rstrata_var": 8}.get(key, 2)
            strata = self.r_stratum if key.startswith("rstrata") else self.v["stratum"]
            self.cache[k] = order(strata, np.random.default_rng(self.seed + [rep, stream]), **kw)
        return self.cache[k]

    def select(self, name, rep, n):
        v, s = self.v, self.v["stratum"]
        r, count = v["r_light"], len(s)

        def rng(stream):
            return np.random.default_rng(self.seed + [rep, stream])

        def stratified(sel, strata=s):
            return sel, lambda st: expand(st, strata, sel)

        def plain(sel):
            return sel, lambda st: st[sel].sum(0)

        def weighted(sel, p):
            return sel, lambda st: (st[sel] / p[sel, None]).sum(0)

        variance_rules = {
            "area_variance": "area", "r_variance": "r", "shuffled_r_variance": "shuffled",
            "surface_brightness_variance": "surf", "stratum_total_r": "total_r",
            "stratum_mean_surface_brightness": "mean_surf",
        }
        if name in variance_rules:
            key = variance_rules[name]
            return stratified(self._order(key, rep, priority_scale=self.scatter[key])[:n])
        if name.startswith("r_variance_eps"):
            eps = float(name.rsplit("_", 1)[1])
            return stratified(self._order(name, rep, priority_scale=self.scatter["r"], eps=eps)[:n])
        if name == "proportional_radial":
            return stratified(self._order("radial", rep)[:n])
        if name == "proportional_radial_min_fraction":
            return stratified(self._order("radial_min", rep, rule="min_fraction")[:n])
        if name in self.ranked:
            return plain(self.ranked[name][:n])
        if name == "uniform":
            return plain(rng(3).permutation(count)[:n])
        if name == "pps_r_unweighted":
            keys = rng(4).exponential(size=count) / np.maximum(r, 1e-12)
            return plain(np.argsort(keys)[:n])
        if name == "pps_r_horvitz_thompson":
            return weighted(*systematic_pps(r, n, rng(5)))
        if name == "radial_strata_pps_r_horvitz_thompson":
            size = np.bincount(s, minlength=3)
            quota = n * size / count
            k = np.maximum(np.floor(quota).astype(int), 1)
            for h in np.argsort(-(quota - np.floor(quota)), kind="stable"):
                if k.sum() < n:
                    k[h] += 1
            g, sel, p = rng(6), [], np.ones(count)
            for h in range(3):
                m = np.flatnonzero(s == h)
                take, pm = systematic_pps(r[m], min(k[h], len(m)), g)
                sel.extend(m[take])
                p[m] = pm
            return weighted(np.array(sel), p)
        if name == "half_top_r_half_uniform":
            c = (n + 1) // 2
            head, rest = self.ranked["top_r"][:c], self.ranked["top_r"][c:]
            tail = rng(7).permutation(rest)[:n - c]
            return (np.r_[head, tail],
                    lambda st: st[head].sum(0) + len(rest) / len(tail) * st[tail].sum(0))
        if name in ("radial_order_r_control_variate", "r_variance_order_r_control_variate"):
            key = "radial" if name.startswith("radial") else "r"
            kw = {} if key == "radial" else {"priority_scale": self.scatter["r"]}
            sel = self._order(key, rep, **kw)[:n]
            return sel, lambda st: regression_cv(st, r, s, sel)
        if name == "r_tercile_strata_proportional":
            return stratified(self._order("rstrata", rep)[:n], self.r_stratum)
        if name == "r_tercile_strata_r_variance":
            sel = self._order("rstrata_var", rep, priority_scale=self.r_scatter_rs)[:n]
            return stratified(sel, self.r_stratum)
        raise KeyError(name)


POLICIES = (
    "area_variance", "r_variance", "shuffled_r_variance", "proportional_radial",
    "proportional_radial_min_fraction", "uniform", "pps_r_unweighted",
    "pps_r_horvitz_thompson", "radial_strata_pps_r_horvitz_thompson", "top_r", "top_area",
    "most_central", "top_halpha_eligible_oracle", "half_top_r_half_uniform",
    "stratum_total_r", "stratum_mean_surface_brightness", "surface_brightness_variance",
    "radial_order_r_control_variate", "r_variance_order_r_control_variate",
    "r_variance_eps_0", "r_variance_eps_0.3", "r_variance_eps_0.5", "r_variance_eps_1",
    "r_tercile_strata_proportional", "r_tercile_strata_r_variance",
)
