"""Offline audit replay. No external data or photometry are opened."""
import contextlib
import io
import json
from pathlib import Path
import time

import analytic_controls
import metadata_audit

HERE = Path(__file__).resolve().parent


def main():
    started = time.perf_counter()
    metadata_audit.self_test()
    metadata = json.loads((HERE / "metadata-audit.json").read_text(encoding="utf-8-sig"))
    assert metadata["sn_rows_read"] == metadata["lightcurves_read"] == 0
    assert metadata["observing_log_row_groups_read"] == 0
    log = metadata["observing_logs"]
    summary = log["footer_summary"]
    assert summary["declared_rows"] == summary["row_group_row_count_sum"]
    schema = {item["name"]: item for item in log["schema"]}
    assert schema["schema"]["children"] == len(schema)-1
    required = {"mjd", "band", "fieldid", "fieldra", "fielddec", "rcid",
                "maglimit", "zp", "gain", "expid", "infobits", "skynoise"}
    assert required <= set(schema)
    assert schema["mjd"]["physical_type"] == 4  # Parquet FLOAT, not DOUBLE.
    assert summary["footer_statistics_only"]["rcid"]["minimum"] == 0
    assert summary["footer_statistics_only"]["rcid"]["maximum"] == 63
    output = io.StringIO()
    with contextlib.redirect_stdout(output):
        analytic_controls.main()
    recomputed = json.loads(output.getvalue())
    recorded = json.loads((HERE / "analytic-controls.json").read_text(encoding="utf-8-sig"))
    for data in [recomputed, recorded]:
        del data["runtime_seconds"]
    assert recomputed == recorded
    field_path = HERE / 'field-audit.json'
    if field_path.exists():
        fields = json.loads(field_path.read_text(encoding='utf-8-sig'))
        assert fields['raw_metadata_bytes'] <= 5_000_000
        assert sum(int(k)*v for k,v in fields['quadrants_per_exposure_histogram'].items()) == fields['rows']
        assert sum(fields['quadrants_per_exposure_histogram'].values()) == fields['distinct_exposures']
        assert sum(sum(v.values()) for v in fields['exposures_by_field_and_band'].values()) == fields['distinct_exposures']
        assert sum(v['quadrant_records'] for v in fields['bands'].values()) == fields['rows']
        assert fields['target_fluxes_read'] == fields['images_downloaded'] == 0
    print(json.dumps({"status": "pass", "offline": True,
                      "assertions": "parser, schema, footer invariants and exact analytic replay",
                      "runtime_seconds": time.perf_counter()-started}, indent=2))


if __name__ == "__main__":
    main()
