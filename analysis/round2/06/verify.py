"""Offline consistency checks of saved metadata diagnostics; no archive access."""
import json,time
from pathlib import Path
import ceers_metadata
import msa_reconcile

def main():
 start=time.monotonic();here=Path(__file__).resolve().parent
 a=json.loads((here/'metadata-summary.json').read_text(encoding='utf-8-sig'))
 b=json.loads((here/'reconciliation-summary.json').read_text(encoding='utf-8-sig'))
 m=json.loads((here/'msa-reconciliation.json').read_text(encoding='utf-8-sig'))
 ceers_metadata.self_test();msa_reconcile.self_test()
 assert a['diagnostic']['canonical_metadata_sha256']==b['diagnostic']['canonical_metadata_sha256']
 assert b['yield_metadata_diagnostic']['raw_sha256']==m['yield_metadata_sha256']
 config=m['configuration_diagnostics']
 assert len(config)==6 and len({r['pointing'] for r in config})==6
 assert sum(r['release_medium_ids'] for r in config)==316
 assert all(r['release_ids_missing_from_source_info']==0 and r['caom_source_tokens_absent_configuration']==0 for r in config)
 assert all(r['matched_separation_arcsec_min_max'][1]<1e-8 for r in config)
 assert sum(r['strict_three_pixel_metadata_ceiling_rows'] for r in config)==17
 assert sum(r['strict_three_pixel_configured_nod_support']['distinct_nod_count_histogram'].get('3',0) for r in config)==14
 for r in config:
  for key in ('release_only_shutter_support','caom_only_shutter_support','strict_three_pixel_configured_nod_support'):
   assert sum(r[key]['distinct_nod_count_histogram'].values())==r[key]['source_count']
  assert r['science_flux_read'] is False and r['raw_metadata_exported'] is False
 assert sum(r['release_only_shutter_support']['source_count'] for r in config)==7
 assert sum(r['caom_only_shutter_support']['source_count'] for r in config)==2
 print(json.dumps({'status':'pass','scope':'synthetic controls and saved aggregate consistency only','network_access':False,'runtime_s':time.monotonic()-start},indent=2))
if __name__=='__main__':main()
