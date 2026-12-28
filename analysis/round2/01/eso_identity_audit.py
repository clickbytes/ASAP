"""Bounded ESO TAP metadata probe. Never requests spectra or access URLs."""
import csv
import datetime
import hashlib
import io
import json
import time
import urllib.parse
import urllib.request

ENDPOINT='https://archive.eso.org/tap_obs/sync'


def query(adql):
    url=ENDPOINT+'?'+urllib.parse.urlencode({'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv','QUERY':adql})
    with urllib.request.urlopen(url,timeout=35) as response:
        raw=response.read(2_000_001)
    if len(raw)>2_000_000:
        raise ValueError('Metadata byte budget exceeded')
    return list(csv.DictReader(io.StringIO(raw.decode()))), {'query':adql,'bytes':len(raw),'sha256':hashlib.sha256(raw).hexdigest()}


def main():
    start=time.perf_counter()
    out={'kind':'ESO_metadata_identity_probe','accessed_utc':datetime.datetime.now(datetime.timezone.utc).isoformat(),
         'endpoint':ENDPOINT,'flux_requests':0,'raw_files_exported':0,'requests':[]}
    out['attempted_schema_query']="SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name='ivoa.ObsCore'"
    out['read_timeout_seconds']=35
    try:
        schema,provenance=query("SELECT column_name FROM TAP_SCHEMA.columns WHERE table_name='ivoa.ObsCore'")
        out['requests'].append(provenance)
        names={r['column_name'] for r in schema}
        allowed=['obs_id','obs_collection','target_name','t_min','t_max','em_min','em_max','em_res_power',
                 'obs_release_date','data_rights','instrument_name','proposal_id']
        selected=[n for n in allowed if n in names]
        out['available_requested_columns']=selected
        if not {'target_name','instrument_name'} <= names:
            raise ValueError('Expected target/instrument columns absent')
        adql='SELECT TOP 1000 '+','.join(selected)+" FROM ivoa.ObsCore WHERE target_name LIKE '%0515%' AND instrument_name LIKE '%UVES%'"
        rows,provenance=query(adql)
        out['requests'].append(provenance)
        out['returned_metadata_rows']=len(rows)
        out['possibly_truncated']=len(rows)==1000
        for field in ['obs_collection','target_name','data_rights','instrument_name','proposal_id']:
            if field in selected:
                out[field+'_values']=sorted({r[field] for r in rows})
        for field in ['t_min','t_max','em_min','em_max','em_res_power']:
            vals=[float(r[field]) for r in rows if r.get(field) not in [None,'','NaN','nan']]
            out[field+'_range']=[min(vals),max(vals)] if vals else None
        out['limits']=['Target substring is reconnaissance, not verified object identity',
                       'ObsCore reduced products do not establish original seven exposure identities',
                       'No grating keyword or calibration association inferred from coverage envelopes',
                       'No access URLs, scientific fluxes or source rows exported']
        out['status']='metadata_probe_complete'
    except Exception as error:
        out['status']='blocked'
        out['error']=type(error).__name__+': '+str(error)
        out['limits']=['Failed query does not prove that exposures or calibrations are absent']
    out['runtime_seconds']=time.perf_counter()-start
    print(json.dumps(out,indent=2))


if __name__=='__main__':
    main()
