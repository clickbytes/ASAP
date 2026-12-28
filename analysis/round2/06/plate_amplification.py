"""Metadata-only plate-offset amplification; no outcomes or fluxes selected."""
import contextlib,csv,gzip,io,json,runpy,sys,time,hashlib
from pathlib import Path
from zipfile import ZipFile
from collections import defaultdict
import numpy as np
ROOT=Path(__file__).resolve().parents[3]
def main(stage):
 start=time.monotonic();module=runpy.run_path(str(ROOT/'analysis/round2/03/multiplicity.py'),run_name='metadata_only_import')
 captured={};code=module['run'].__code__
 def hook(frame,event,arg):
  if event=='return' and frame.f_code is code:captured.update(frame.f_locals)
 sys.setprofile(hook)
 try:
  with contextlib.redirect_stdout(io.StringIO()):report=module['run'](stage,False)
 finally:sys.setprofile(None)
 assert report['outcomes_accessed'] is False
 plates=[]
 with ZipFile(ROOT/'results/sdss-sky/sdss-replay.zip') as archive:
  with gzip.GzipFile(fileobj=archive.open('galaktyki.csv.gz')) as stream:
   reader=csv.reader(io.TextIOWrapper(stream));header=next(reader)
   names=('plate','mjd','fiberid','z','lgm_tot_p50','d4000','petror50_r');ix={k:header.index(k) for k in names}
   for row in reader:
    key=tuple(int(row[ix[k]]) for k in names[:3])
    if key not in captured['eligible']:continue
    z,m,d,r=(float(row[ix[k]]) for k in names[3:])
    if not all(np.isfinite([z,m,d,r])) or r<=0:continue
    source=captured['rows'][len(plates)]
    assert np.array_equal(source['covariates'],[z,m,d,float(np.log2(r)),r])
    plates.append(key[0])
 assert len(plates)==len(captured['rows'])
 frozen=set(captured['frozen']);plates=np.array([p for p,r in zip(plates,captured['rows']) if r['stratum'] in frozen]);rows=captured['retained']
 groups=defaultdict(list)
 for i,r in enumerate(rows):groups[r['stratum']].append(i)
 labels=np.array([r['label'] for r in rows],float);x=np.array([r['covariates'][:4] for r in rows]);center=labels.copy()
 for ids in groups.values():center[ids]-=center[ids].mean();x[ids]-=x[ids].mean(axis=0)
 results={}
 for adjusted in (False,True):
  residual=center-x@np.linalg.lstsq(x,center,rcond=None)[0] if adjusted else center.copy()
  denom=float(residual@center)
  if denom<=1e-12:raise ValueError('Group indicator is aliased by metadata design')
  influence=residual/denom;aggregate=defaultdict(float)
  for p,a in zip(plates,influence):aggregate[int(p)]+=float(a)
  coeff=np.array(list(aggregate.values()));l1=float(np.abs(coeff).sum())
  assert abs(influence.sum())<1e-10
  assert all(abs(influence[ids].sum())<1e-10 for ids in groups.values())
  if adjusted:assert np.max(np.abs(influence@x))<1e-10
  results[str(adjusted)]={'plate_count':len(aggregate),'plate_coefficient_sum':float(coeff.sum()),'plate_offset_L1_amplification':l1,'plate_offset_range_amplification':l1/2,'worst_case_contrast_for_plate_offsets_bounded_0p005_dex':.005*l1,'row_influence_L1':float(np.abs(influence).sum())}
 print(json.dumps({'source_multiplicity_sha256_LF':hashlib.sha256((ROOT/'analysis/round2/03/multiplicity.py').read_bytes().replace(b'\r\n',b'\n')).hexdigest(),'archive_sha256':hashlib.sha256((ROOT/'results/sdss-sky/sdss-replay.zip').read_bytes()).hexdigest(),'selected_csv_columns':list(names),'outcomes_accessed':False,'fluxes_selected':False,'retained_rows':len(rows),'strata':len(groups),'designs':results,'runtime_s':time.monotonic()-start,'no_plate_ids_exported':True},indent=2))
if __name__=='__main__':main(Path(sys.argv[1]))
