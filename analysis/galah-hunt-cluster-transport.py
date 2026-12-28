"""P-0056 age transport to GALAH cluster spectra using Hunt membership."""
import argparse
from collections import Counter, defaultdict
import csv
import hashlib
import importlib.util
import json
from pathlib import Path

from astropy.io import fits
import numpy as np


DATA = Path(".git/asap-session-inputs")
INPUTS = {
    "clusters": ("hunt-dr3-clusters.tsv", "a880a9773ade1f745863aca9c45e3a8e2730d1584e17ffb92ba49ffe24f50b0e"),
    "members": ("hunt-dr3-members-p07.tsv", "eaf8356c792726dd3f6fae0a219a51e8d874c6ac003dec92476b048c91eb4845"),
    "spectra": ("galah-dr4-allstar.fits", "97911d4436a42c77eb6d8c2116eecfb28fa927be83302aa66bbeb58d95889693"),
}
CLUSTERS = ("ID", "Name", "AllNames", "Type", "CMDCl50", "dist50", "GLON", "GLAT", "logAge50")
MEMBERS = ("ID", "GaiaDR3", "Prob")
CHEMISTRY = ("fe_h", "y_fe", "ba_fe")
FLAGS = ("flag_sp", "flag_sp_fit", "flag_red", "flag_fe_h", "flag_y_fe", "flag_ba_fe")

spec = importlib.util.spec_from_file_location(
    "cluster_survey_transport", Path(__file__).with_name("cluster-survey-transport.py"))
transport = importlib.util.module_from_spec(spec)
spec.loader.exec_module(transport)


def tsv(path, fields):
    with path.open(encoding="utf-8") as file:
        records = csv.reader((line for line in file if line.strip() and not line.startswith("#")),
                             delimiter="\t")
        if tuple(next(records)) != fields:
            raise ValueError(f"{path.name} has an unexpected schema")
        next(records)
        next(records)
        yield from records


def id_number(raw, minimum=1):
    try:
        value = int(raw)
    except ValueError:
        return None
    return value if minimum <= value <= np.iinfo(np.int64).max else None


def membership(rows):
    by_source = {}
    conflicts = set()
    bad = 0
    count = 0
    for cluster_raw, source_raw, probability_raw in rows:
        count += 1
        cluster, source = id_number(cluster_raw, minimum=0), id_number(source_raw)
        probability = transport.numbers([probability_raw])
        if cluster is None or source is None or probability is None or not 0.7 <= probability[0] <= 1:
            bad += 1
            continue
        if by_source.setdefault(source, cluster) != cluster:
            conflicts.add(source)
    for source in conflicts:
        by_source.pop(source)
    return by_source, {"membership_native_rows": count, "membership_ineligible_rows": bad,
                       "membership_conflicted_sources": len(conflicts),
                       "membership_unique_sources": len(by_source)}


def aliases_for(name, extended):
    return {transport.normalize(text) for text in [name, *extended.split(",")] if text.strip()}


def survey_links(clusters, gaia_labels):
    candidate = {cid: aliases_for(row[0], row[1]) & gaia_labels for cid, row in clusters.items()}
    distinct = Counter(name for names in candidate.values() for name in names)
    forbidden_labels = {name for name, count in distinct.items() if count > 1}
    for names in candidate.values():
        if len(names) > 1:
            forbidden_labels.update(names)
    blocked = {cid for cid, names in candidate.items() if names & forbidden_labels}
    linked = {cid: next(iter(names)) for cid, names in candidate.items() if names and cid not in blocked}
    return linked, blocked, forbidden_labels


def planar_radius_kpc(dist_pc, lon_deg, lat_deg):
    planar = dist_pc * np.cos(np.radians(lat_deg)) / 1000
    lon = np.radians(lon_deg)
    return float(np.hypot(8.2 - planar * np.cos(lon), planar * np.sin(lon)))


def stellar_groups(path, member_map, eligible_cluster_ids):
    with fits.open(path, memmap=True) as hdus:
        table = hdus[1].data
        native_ids = table["gaiadr3_source_id"]
        positive_ids = native_ids[native_ids > 0]
        ids, counts = np.unique(positive_ids, return_counts=True)
        duplicates = ids[counts > 1]
        membership_ids = np.fromiter(
            (source for source, cluster in member_map.items() if cluster in eligible_cluster_ids),
            dtype=np.int64)
        selected = np.flatnonzero(np.isin(native_ids, membership_ids) & ~np.isin(native_ids, duplicates))
        summary = {"galah_native_rows": len(native_ids), "galah_duplicate_positive_ids": len(duplicates),
                   "galah_unique_members_on_eligible_clusters": len(selected)}

        flags = np.column_stack([table[name][selected] for name in FLAGS])
        flag_mask = (flags == 0).all(axis=1)
        summary["galah_after_quality_flags"] = int(flag_mask.sum())
        teff, gravity, snr = [table[key][selected] for key in ("teff", "logg", "snr_px_ccd3")]
        parameter_mask = ((teff >= 3800) & (teff <= 5500) & (gravity >= 1.5) & (gravity <= 3.5)
                          & np.isfinite(snr) & (snr > 30))
        summary["galah_after_parameters_and_snr"] = int((parameter_mask & flag_mask).sum())
        chemistry = np.column_stack([table[name][selected] for name in CHEMISTRY])
        keep = np.isfinite(chemistry).all(axis=1) & parameter_mask & flag_mask
        groups = defaultdict(list)
        for source, abundances in zip(native_ids[selected[keep]], chemistry[keep]):
            groups[member_map[int(source)]].append(abundances)
        summary["galah_complete_stars"] = int(keep.sum())
        summary["clusters_with_any_complete_galah_member"] = len(groups)
    return groups, summary


def make_fit_inputs(gaia, clusters, links, blocked_clusters, blocked_labels, groups, eligible):
    compare = {label: ("", "", "", "", "") for label in links.values()}
    targets = 0
    for cid, rows in groups.items():
        if cid not in eligible or cid in blocked_clusters or len(rows) < 3:
            continue
        _name, _extended, _kind, _quality, dist, lon, lat, age = clusters[cid]
        position = transport.numbers([dist, lon, lat])
        if position is None or position[0] <= 0:
            radius_pc = ""
        else:
            radius_pc = planar_radius_kpc(*position) * 1000
        chemistry = np.median(rows, axis=0)
        if cid in links:
            compare[links[cid]] = ("", radius_pc, *chemistry)
        else:
            numerical_age = transport.numbers([age])
            age_gyr = float(10**(numerical_age[0] - 9)) if numerical_age is not None else ""
            compare[f"hunt:{cid}"] = (age_gyr, radius_pc, *chemistry)
            targets += 1
    return {k: v for k, v in gaia.items() if k not in blocked_labels}, compare, targets


def run(paths):
    gaia, gaia_counts, gaia_ambiguous = transport.read_source(
        DATA / "gaia-eso-open-clusters.tsv", "gaia_eso")
    cluster_rows = list(tsv(paths["clusters"], CLUSTERS))
    cluster_ids = [id_number(row[0], minimum=0) for row in cluster_rows]
    counts = Counter(cid for cid in cluster_ids if cid is not None)
    clusters = {cid: row[1:] for cid, row in zip(cluster_ids, cluster_rows)
                if cid is not None and counts[cid] == 1}
    links, blocked, blocked_labels = survey_links(clusters, set(gaia) | gaia_ambiguous)
    blocked_labels |= gaia_ambiguous
    blocked |= {cid for cid, label in links.items() if label in gaia_ambiguous}
    links = {cid: label for cid, label in links.items() if cid not in blocked}
    eligible = set()
    for cid, row in clusters.items():
        q = transport.numbers([row[3]])
        if row[2].strip() == "o" and q is not None and 0.5 <= q[0] <= 1 and cid not in blocked:
            eligible.add(cid)
    member_map, membership_counts = membership(tsv(paths["members"], MEMBERS))
    groups, survey_counts = stellar_groups(paths["spectra"], member_map, eligible)
    first, second, targets = make_fit_inputs(
        gaia, clusters, links, blocked, blocked_labels, groups, eligible)
    return {
        "protocol": "P-0056", "gaia_source_digest": transport.DIGESTS["gaia_eso"],
        "input_sha256": {key: value[1] for key, value in INPUTS.items()},
        "gaia_eso_input_counts": gaia_counts,
        "hunt_cluster_rows": len(cluster_rows),
        "hunt_cluster_unique_valid_id_rows": len(clusters),
        "hunt_open_clusters_passing_cmd": len(eligible),
        "hunt_gaia_eso_unique_alias_matches_before_support": len(links),
        "hunt_alias_ambiguity_exclusions": len(blocked),
        "galah_nonanchor_clusters_with_three_members_before_age_position": targets,
        **membership_counts, **survey_counts, "comparison": transport.score(first, second),
    }


def self_test():
    assert id_number("9007199254740993") != id_number("9007199254740992")
    assert id_number("92133720368547758080") is None and id_number("0", minimum=0) == 0
    mapping, counts = membership([("1", "4", ".7"), ("2", "4", ".8"),
                                  ("1", "5", ".8"), ("1", "6", ".699")])
    assert mapping == {5: 1} and counts["membership_conflicted_sources"] == 1
    assert np.isclose(planar_radius_kpc(1000, 0, 0), 7.2)
    assert np.isclose(planar_radius_kpc(1000, 180, 0), 9.2)
    assert np.isclose(planar_radius_kpc(1000, 0, 90), 8.2)
    fixtures = {1: ("NGC 1", "alt", "o", "1", "1000", "0", "0", "ignored")}
    linked, blocked, labels = survey_links(fixtures, {"ngc1"})
    assert linked == {1: "ngc1"} and not blocked and not labels
    first, second, targets = make_fit_inputs(
        {"ngc1": (0, 0, 0.04, 0.04, 0.04)}, fixtures, linked,
        blocked, labels, {1: np.full((3, 3), 0.01)}, {1})
    assert targets == 0 and np.allclose(transport.anchors(first, second, {"ngc1"}), 0.03)
    assert survey_links({**fixtures, 2: ("other", "NGC 1")}, {"ngc1"})[1] == {1, 2}
    assert survey_links(fixtures, {"ngc1", "alt"})[2] == {"ngc1", "alt"}
    print("P-0056: ten synthetic assertions pass")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score", action="store_true")
    parser.add_argument("--output", type=Path, default=DATA / "galah-hunt-cluster-transport-report.json")
    args = parser.parse_args()
    self_test()
    if args.score:
        paths = {key: DATA / filename for key, (filename, digest) in INPUTS.items()}
        for key, path in paths.items():
            with path.open("rb") as stream:
                if hashlib.file_digest(stream, "sha256").hexdigest() != INPUTS[key][1]:
                    raise ValueError(f"input digest mismatch for {key}")
        args.output.write_text(json.dumps(run(paths), indent=2, allow_nan=False) + "\n",
                               encoding="utf-8")


if __name__ == "__main__":
    main()
