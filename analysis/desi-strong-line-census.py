"""P-0059 q-blind aggregate support census for DESI DR1 and SDSS DR8.

Default execution performs synthetic SQL/CSV checks only.  The explicit
``--execute-aggregate`` path sends one fixed query and accepts only its twelve
aggregate rows; it never downloads or emits candidate-level records, line
measurements, q values, centroids, velocities, wavelengths, or line ratios.

The SQL uses the public Data Lab nearest-neighbour table
``desi_dr1.x1p5__zpix__sdss_dr17__specobj`` (``id1`` -> ``zpix.id`` and
``id2`` -> ``specobj.specobjid``), the DESI DR1 stellar-mass/emission-line VAC
joined by ``targetid`` plus its survey/program/healpix identifiers, and the
SDSS DR8 MPA-JHU ``galspecline`` catalog joined by ``specobjid``.  Membership
in ``galspecline`` supplies the legacy MPA-JHU support restriction; no
substitute eBOSS-DAP catalog is used.

Source documentation:
* DESI VAC: https://data.desi.lbl.gov/doc/releases/dr1/vac/stellar-mass-emline/
* Data Lab DESI tables: https://datalab.noirlab.edu/data/desi
* Data Lab SDSS tables: https://datalab.noirlab.edu/data/sdss
* Data Lab query manager: https://datalab.noirlab.edu/docs/manual/UsingAstroDataLab/ServiceInterfaces/QueryManager/QueryManager.html
* Data Lab xmatch example and exact ID joins:
  https://datalab.noirlab.edu/help/index.php?qa=3262&qa_1=question-format-desi-dr1-x1p5__zpix__sdss-dr17__specobj&show=3265
* SDSS galSpecLine data model: https://data.sdss.org/datamodel/files/SPECTRO_REDUX/galSpecLine.html

Availability note: a prior schema-only request to Data Lab TAP synchronous
service returned a JDBC connection-pool timeout before SQL execution.  This
script uses the documented Query Manager synchronous endpoint and sends just
one full-support aggregate query.  It intentionally does not fan out into
sky-sector queries: that would add load and could double-count spectra/plates
at sector boundaries.  Any service or parse failure leaves the census blocked;
there is no partial result or automatic retry.

Ambiguity definition: after quality/redshift/radius cuts, identical
``targetid, specobjid`` edges are represented once.  An edge is removed if
more than one distinct zpix row produced that same edge, if its DESI target
has more than one SDSS endpoint, or if its SDSS spectrum has more than one
DESI endpoint.  This is only ambiguity visible in the published nearest-
neighbour table; it cannot detect omitted runner-up neighbours.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from datetime import datetime, timezone


QUERY_URL = "https://datalab.noirlab.edu/query/query"
AUTH_TOKEN = "anonymous.0.0.anon_access"
EXPECTED_COLUMNS = (
    "z_bin",
    "strength_cut",
    "unique_sdss_spectra",
    "unique_desi_targets",
    "matched_pairs",
    "distinct_sdss_plates",
)
Z_BINS = (
    ("0.02-0.06", 0.02, 0.06, False),
    ("0.06-0.10", 0.06, 0.10, False),
    ("0.10-0.14", 0.10, 0.14, False),
    ("0.14-0.22", 0.14, 0.22, True),
)
STRENGTH_CUTS = (10, 15, 20)


def build_query() -> str:
    """Return the one fixed SQL statement; no input is interpolated."""
    return r"""
WITH base_candidates AS (
    SELECT DISTINCT
        z.id AS zpix_id,
        z.targetid,
        z.survey,
        z.program,
        z.healpix,
        s.specobjid,
        s.plate,
        s.z AS sdss_z
    FROM desi_dr1.x1p5__zpix__sdss_dr17__specobj AS x
    JOIN desi_dr1.zpix AS z ON z.id = x.id1
    JOIN sdss_dr17.specobj AS s ON s.specobjid = x.id2
    WHERE x.distance <= 1.5
      AND z.zcat_primary IS TRUE
      AND z.objtype = 'TGT'
      AND z.spectype = 'GALAXY'
      AND z.zwarn = 0
      AND s.class = 'GALAXY'
      AND s.zwarning = 0
      AND ABS(z.z - s.z) <= 0.001
      AND s.z >= 0.02
      AND s.z <= 0.22
),
edge_rows AS (
    SELECT targetid, specobjid, COUNT(*) AS zpix_rows
    FROM base_candidates
    GROUP BY targetid, specobjid
),
edge_keys AS (
    SELECT targetid, specobjid
    FROM edge_rows
),
target_degree AS (
    SELECT targetid, COUNT(*) AS n_sdss
    FROM edge_keys
    GROUP BY targetid
),
sdss_degree AS (
    SELECT specobjid, COUNT(*) AS n_desi
    FROM edge_keys
    GROUP BY specobjid
),
unambiguous AS (
    SELECT b.targetid, b.survey, b.program, b.healpix,
           b.specobjid, b.plate, b.sdss_z
    FROM base_candidates AS b
    JOIN edge_rows AS e
      ON e.targetid = b.targetid AND e.specobjid = b.specobjid
    JOIN target_degree AS td ON td.targetid = b.targetid
    JOIN sdss_degree AS sd ON sd.specobjid = b.specobjid
    WHERE e.zpix_rows = 1
      AND td.n_sdss = 1
      AND sd.n_desi = 1
),
line_rows_raw AS (
    SELECT DISTINCT
        u.targetid,
        u.specobjid,
        u.plate,
        u.sdss_z,
        d.oiii4959_flux AS desi_4959_flux,
        d.oiii4959_fluxerr AS desi_4959_err,
        d.oiii5007_flux AS desi_5007_flux,
        d.oiii5007_fluxerr AS desi_5007_err,
        g.oiii_4959_flux AS sdss_4959_flux,
        g.oiii_4959_flux_err AS sdss_4959_err,
        g.oiii_5007_flux AS sdss_5007_flux,
        g.oiii_5007_flux_err AS sdss_5007_err
    FROM unambiguous AS u
    JOIN desi_dr1.stellar_mass_emline AS d
      ON d.targetid = u.targetid
     AND d.survey = u.survey
     AND d.program = u.program
     AND d.healpix = u.healpix
    JOIN sdss_dr8.galspecline AS g ON g.specobjid = u.specobjid
    WHERE d.oiii4959_fluxerr > 0
      AND d.oiii5007_fluxerr > 0
      AND g.oiii_4959_flux_err > 0
      AND g.oiii_5007_flux_err > 0
      AND d.oiii4959_flux > '-Infinity'::double precision
      AND d.oiii4959_flux < 'Infinity'::double precision
      AND d.oiii5007_flux > '-Infinity'::double precision
      AND d.oiii5007_flux < 'Infinity'::double precision
      AND g.oiii_4959_flux > '-Infinity'::double precision
      AND g.oiii_4959_flux < 'Infinity'::double precision
      AND g.oiii_5007_flux > '-Infinity'::double precision
      AND g.oiii_5007_flux < 'Infinity'::double precision
),
line_pair_counts AS (
    SELECT targetid, specobjid, COUNT(*) AS n_rows
    FROM line_rows_raw
    GROUP BY targetid, specobjid
),
line_rows AS (
    SELECT r.*
    FROM line_rows_raw AS r
    JOIN line_pair_counts AS c
      ON c.targetid = r.targetid AND c.specobjid = r.specobjid
    WHERE c.n_rows = 1
),
bins AS (
    SELECT '0.02-0.06' AS z_bin, 0.02::double precision AS z_lo,
           0.06::double precision AS z_hi, FALSE AS hi_inclusive
    UNION ALL SELECT '0.06-0.10', 0.06, 0.10, FALSE
    UNION ALL SELECT '0.10-0.14', 0.10, 0.14, FALSE
    UNION ALL SELECT '0.14-0.22', 0.14, 0.22, TRUE
),
thresholds AS (
    SELECT 10 AS strength_cut
    UNION ALL SELECT 15
    UNION ALL SELECT 20
)
SELECT
    b.z_bin AS z_bin,
    t.strength_cut AS strength_cut,
    COUNT(DISTINCT m.specobjid) AS unique_sdss_spectra,
    COUNT(DISTINCT m.targetid) AS unique_desi_targets,
    COUNT(m.targetid) AS matched_pairs,
    COUNT(DISTINCT m.plate) AS distinct_sdss_plates
FROM bins AS b
CROSS JOIN thresholds AS t
LEFT JOIN line_rows AS m
  ON m.sdss_z >= b.z_lo
 AND (m.sdss_z < b.z_hi OR (b.hi_inclusive AND m.sdss_z <= b.z_hi))
 AND m.desi_4959_flux >= t.strength_cut * m.desi_4959_err
 AND m.desi_5007_flux >= t.strength_cut * m.desi_5007_err
 AND m.sdss_4959_flux >= t.strength_cut * m.sdss_4959_err
 AND m.sdss_5007_flux >= t.strength_cut * m.sdss_5007_err
GROUP BY b.z_bin, b.z_lo, t.strength_cut
ORDER BY b.z_lo, t.strength_cut
""".strip()


def parse_aggregate_csv(text: str) -> list[dict[str, int | str]]:
    """Accept only the fixed twelve-row, six-column aggregate schema."""
    reader = csv.DictReader(io.StringIO(text))
    if tuple(reader.fieldnames or ()) != EXPECTED_COLUMNS:
        raise ValueError("unexpected_aggregate_columns")
    rows = list(reader)
    expected_keys = {
        (zbin[0], cut) for zbin in Z_BINS for cut in STRENGTH_CUTS
    }
    parsed: list[dict[str, int | str]] = []
    observed_keys: set[tuple[str, int]] = set()
    for row in rows:
        z_bin = row["z_bin"]
        if z_bin not in {item[0] for item in Z_BINS}:
            raise ValueError("unexpected_redshift_bin")
        try:
            strength_cut = int(row["strength_cut"])
            values = {
                name: int(row[name])
                for name in EXPECTED_COLUMNS[2:]
            }
        except (TypeError, ValueError) as error:
            raise ValueError("aggregate_count_not_integer") from error
        if any(value < 0 for value in values.values()):
            raise ValueError("aggregate_count_negative")
        key = (z_bin, strength_cut)
        if key in observed_keys:
            raise ValueError("duplicate_aggregate_cell")
        observed_keys.add(key)
        parsed.append({"z_bin": z_bin, "strength_cut": strength_cut, **values})
    if observed_keys != expected_keys:
        raise ValueError("aggregate_grid_incomplete")
    if len(parsed) != 12:
        raise ValueError("aggregate_row_count_invalid")
    return parsed


def run_self_test() -> None:
    sql = build_query()
    lower = sql.lower()
    required = (
        "from desi_dr1.x1p5__zpix__sdss_dr17__specobj as x",
        "join desi_dr1.zpix as z on z.id = x.id1",
        "join sdss_dr17.specobj as s on s.specobjid = x.id2",
        "x.distance <= 1.5",
        "z.zcat_primary is true",
        "z.objtype = 'tgt'",
        "z.spectype = 'galaxy'",
        "z.zwarn = 0",
        "s.class = 'galaxy'",
        "s.zwarning = 0",
        "abs(z.z - s.z) <= 0.001",
        "d.targetid = u.targetid",
        "d.survey = u.survey",
        "d.program = u.program",
        "d.healpix = u.healpix",
        "g.specobjid = u.specobjid",
        "g.oiii_4959_flux_err > 0",
        "g.oiii_5007_flux_err > 0",
        "m.sdss_z >= b.z_lo",
        "m.sdss_z < b.z_hi",
        "m.desi_4959_flux >= t.strength_cut * m.desi_4959_err",
        "m.desi_5007_flux >= t.strength_cut * m.desi_5007_err",
        "m.sdss_4959_flux >= t.strength_cut * m.sdss_4959_err",
        "m.sdss_5007_flux >= t.strength_cut * m.sdss_5007_err",
        "select 10 as strength_cut",
        "union all select 15",
        "union all select 20",
        "count(distinct m.specobjid)",
        "count(distinct m.targetid)",
        "count(m.targetid) as matched_pairs",
        "count(distinct m.plate)",
    )
    assert all(fragment in lower for fragment in required)
    assert "select *" not in lower
    final_projection = lower.rsplit("select", 1)[1].split("from bins as b", 1)[0]
    assert "as targetid" not in final_projection
    assert "as specobjid" not in final_projection
    assert "as plate" not in final_projection
    assert "as q" not in final_projection
    assert "as centroid" not in final_projection
    assert "as velocity" not in final_projection

    header = ",".join(EXPECTED_COLUMNS)
    body = [header]
    for zbin, _, _, _ in Z_BINS:
        for cut in STRENGTH_CUTS:
            body.append(f"{zbin},{cut},2,3,2,1")
    rows = parse_aggregate_csv("\n".join(body))
    assert len(rows) == 12
    assert rows[-1]["strength_cut"] == 20
    try:
        parse_aggregate_csv("z_bin,strength_cut,targetid\n0.02-0.06,10,123")
    except ValueError as error:
        assert str(error) == "unexpected_aggregate_columns"
    else:
        raise AssertionError("candidate-level columns must be rejected")
    try:
        parse_aggregate_csv("\n".join(body[:-1]))
    except ValueError as error:
        assert str(error) == "aggregate_grid_incomplete"
    else:
        raise AssertionError("incomplete aggregate grid must be rejected")


def execute_aggregate() -> dict[str, object]:
    """Send one synchronous query and return aggregate-only data/provenance."""
    import requests

    sql = build_query()
    encoded_sql_hash = hashlib.sha256(sql.encode("utf-8")).hexdigest()
    timestamp = datetime.now(timezone.utc).isoformat()
    response = None
    try:
        response = requests.get(
            QUERY_URL,
            params={"sql": sql, "ofmt": "csv", "async": "false"},
            headers={"X-DL-AuthToken": AUTH_TOKEN, "Accept": "text/csv"},
            timeout=(10, 180),
        )
        content = response.content
        provenance = {
            "query_url": QUERY_URL,
            "retrieved_utc": timestamp,
            "http_status": int(response.status_code),
            "content_type": response.headers.get("Content-Type"),
            "response_bytes": len(content),
            "response_sha256": hashlib.sha256(content).hexdigest(),
            "query_sql_sha256": encoded_sql_hash,
        }
        if response.status_code != 200:
            return {
                "status": "blocked_service_failure",
                "provenance": provenance,
                "error": f"http_{response.status_code}",
            }
        try:
            aggregates = parse_aggregate_csv(content.decode("utf-8-sig"))
        except (UnicodeDecodeError, ValueError) as error:
            return {
                "status": "blocked_response_schema_failure",
                "provenance": provenance,
                "error": f"{type(error).__name__}:{error}",
            }
        return {
            "status": "aggregate_only_complete",
            "provenance": provenance,
            "output_columns": list(EXPECTED_COLUMNS),
            "ambiguity_definition": (
                "deduplicated targetid/specobjid edges; remove edges with >1 source zpix row, "
                "target degree >1, or SDSS spectrum degree >1; exclude duplicate line rows"
            ),
            "nearest_neighbor_limitation": (
                "published xmatch table omits runner-up neighbors, so complete positional "
                "ambiguity cannot be certified"
            ),
            "planning_reference_independent_units": 171,
            "aggregates": aggregates,
            "query_sql": sql,
        }
    except requests.RequestException as error:
        return {
            "status": "blocked_service_failure",
            "provenance": {
                "query_url": QUERY_URL,
                "retrieved_utc": timestamp,
                "query_sql_sha256": encoded_sql_hash,
            },
            "error": f"{type(error).__name__}:{error}",
        }
    finally:
        if response is not None:
            response.close()


def main(argv: list[str] | None = None) -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--self-test", action="store_true", help="run synthetic checks only (default)")
    parser.add_argument("--show-sql", action="store_true", help="print the fixed aggregate query without connecting")
    parser.add_argument("--execute-aggregate", action="store_true", help="query Data Lab and return only aggregate rows")
    args = parser.parse_args(argv)
    if sum((args.self_test, args.show_sql, args.execute_aggregate)) > 1:
        parser.error("choose only one action")
    if args.show_sql:
        print(build_query())
        return 0
    if args.execute_aggregate:
        result = execute_aggregate()
        print(json.dumps(result, indent=2, sort_keys=True))
        return 0 if result["status"] == "aggregate_only_complete" else 2
    run_self_test()
    print("P-0059 synthetic checks passed; no metadata query was sent.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
