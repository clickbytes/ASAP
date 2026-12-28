"""Saved-aggregate spatial sensitivity only; no catalogue/target loading."""
import json,hashlib,time
from pathlib import Path
start=time.perf_counter();root=Path(__file__).resolve().parents[3];path=root/'results/overlap-calibrated-chemical-regions.json';d=json.loads(path.read_text());rows=[r for r in d['octants'] if r['included']]
assert len(rows)==7
D=[r['main_five_element_box']['calibrated_cross_survey_contrast_difference'] for r in rows]
assert abs(sum(D)/7-d['calibrated_cross_survey_contrast_difference'])<1e-12
out=[]
for i,r in enumerate(rows):
 c=r['common_four_cell_support'];raw=c['raw_stratified_pool_counts'];kept=c['retained_pool_counts'];overlap=r['heldout_source_overlap'];
 out.append(dict(octant=r['octant'],discrepancy=D[i],leave_one_octant_out_discrepancy=(sum(D)-D[i])/6,retention_fractions={k:kept[k]/raw[k] for k in raw},shared_ids=overlap['shared_source_ids_any_shell'],shared_fraction_of_apogee=overlap['shared_source_ids_any_shell']/overlap['heldout_apogee_ids_any_shell']))
report=dict(scope='descriptive sensitivity of saved I-0123 aggregates only; no rescore',source_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),octants=out,unsupported_octants=[r['octant'] for r in d['octants'] if not r['included']],missing_octant_discrepancy_needed_for_eight_octant_mean_at_0p03=.03*8-sum(D),missing_octant_discrepancy_needed_for_zero=-sum(D),eight_octant_mean_mathematical_range_with_unconstrained_missing_difference=[(sum(D)-2)/8,(sum(D)+2)/8],shared_ids_across_supported_octants=sum(r['heldout_source_overlap']['shared_source_ids_any_shell'] for r in rows),elapsed_seconds=time.perf_counter()-start)
print(json.dumps(report,indent=2))
