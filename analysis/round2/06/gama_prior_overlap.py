"""Public GAMA positions only; local prior-sample candidate overlap, no uploads."""
import urllib.request,urllib.parse,re,csv,io,json,time,hashlib
from pathlib import Path
from zipfile import ZipFile
import pandas as pd,numpy as np
from scipy.spatial import cKDTree
ROOT=Path(__file__).resolve().parents[3]
def xyz(a):
 r,d=np.radians(a[:,0]),np.radians(a[:,1]);return np.column_stack((np.cos(d)*np.cos(r),np.cos(d)*np.sin(r),np.sin(d)))
def main():
 start=time.monotonic();q='SELECT g.RA,g.Dec FROM G3CGalv10 g JOIN SpecObjv27 s ON g.CATAID=s.CATAID JOIN GaussFitComplexv05 l ON l.SPECID=s.SPECID AND l.CATAID=s.CATAID WHERE s.SURVEY_CODE=5';url='https://www.gama-survey.org/dr4/query/index.php'
 req=urllib.request.Request(url,data=urllib.parse.urlencode({'query':q,'format':'csv','nshow':'1','ndownload':'200000','nsov':'1'}).encode())
 with urllib.request.urlopen(req,timeout=30) as r:
  b=b'';m=None
  while len(b)<150000 and m is None:
   chunk=r.read(4096)
   if not chunk:break
   b+=chunk;m=re.search(rb'href="(\.\./tmp/GAMA_[A-Za-z0-9]+\.csv)"',b)
 if not m:raise ValueError('No positions result; no fallback to outcomes')
 with urllib.request.urlopen(urllib.parse.urljoin(url,m.group(1).decode()),timeout=30) as r:raw=r.read(30000001)
 if len(raw)>30000000:raise ValueError('Positions size bound')
 f=pd.read_csv(io.BytesIO(raw));assert list(f.columns)==['RA','DEC'],str(list(f.columns));assert len(f)==181345,f'Incomplete public response: {len(f)}'
 a=f.to_numpy(float);assert np.isfinite(a).all()
 archive=ROOT/'results/sdss-sky/sdss-replay.zip';digest=hashlib.sha256(archive.read_bytes()).hexdigest();assert digest=='a098852dd385e22373918cd5448321e4e027b45cdd31d3b018281c8253068147'
 with ZipFile(archive) as z:p=pd.read_csv(z.open('galaktyki.csv.gz'),compression='gzip',usecols=['ra','dec'])
 prior=p[['ra','dec']].to_numpy(float);tree=cKDTree(xyz(prior));radius=2*np.sin(np.radians(1/3600)/2)
 matches=tree.query_ball_point(xyz(a),radius);counts=np.array([len(v) for v in matches]);used=[i for v in matches for i in v]
 shifted=a.copy();shifted[:,0]=(shifted[:,0]+1)%360;null=tree.query_ball_point(xyz(shifted),radius)
 out={'query':q,'position_response_sha256':hashlib.sha256(raw).hexdigest(),'position_response_bytes':len(raw),'gama_position_rows':len(a),'prior_rows':len(prior),'prior_archive_sha256':digest,'candidate_radius_arcsec':1,'gama_rows_with_prior_candidate':int(np.sum(counts>0)),'candidate_pairs':len(used),'distinct_prior_rows_matched':len(set(used)),'gama_rows_with_multiple_prior_candidates':int(np.sum(counts>1)),'prior_rows_with_multiple_gama_candidates':len(used)-len(set(used)),'one_degree_RA_shift_candidate_pairs':sum(map(len,null)),'raw_rows_or_positions_exported':False,'local_ids_submitted':False,'runtime_s':time.monotonic()-start}
 print(json.dumps(out,indent=2))
if __name__=='__main__':main()
