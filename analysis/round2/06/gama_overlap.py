"""Anonymous GAMA aggregate-only metadata queries; no local IDs or flux fields."""
import urllib.request,urllib.parse,re,csv,io,json,time,hashlib
from concurrent.futures import ThreadPoolExecutor
ENDPOINT='https://www.gama-survey.org/dr4/query/index.php'
QUERIES={
 'group_structure':'SELECT COUNT(*) AS n, COUNT(DISTINCT CATAID) AS unique_objects, COUNT(DISTINCT CASE WHEN GroupID>0 THEN GroupID END) AS positive_groups, SUM(GroupID=0) AS ungrouped_rows FROM G3CGalv10',
 'spectrum_structure':'SELECT COUNT(*) AS n, COUNT(DISTINCT CATAID) AS unique_objects, COUNT(DISTINCT SPECID) AS unique_spectra FROM SpecObjv27',
 'line_structure':'SELECT COUNT(*) AS n, COUNT(DISTINCT CATAID) AS unique_objects, COUNT(DISTINCT SPECID) AS unique_spectra FROM GaussFitComplexv05',
 'overlap_by_spectrum_origin':'SELECT s.SURVEY, s.SURVEY_CODE, COUNT(*) AS joined_rows, COUNT(DISTINCT g.CATAID) AS unique_objects, SUM(g.GroupID=0) AS ungrouped_rows, SUM(g.GroupID>0) AS grouped_rows FROM G3CGalv10 g JOIN SpecObjv27 s ON g.CATAID=s.CATAID JOIN GaussFitComplexv05 l ON l.SPECID=s.SPECID AND l.CATAID=s.CATAID GROUP BY s.SURVEY,s.SURVEY_CODE',
 'nominal_four_line_support':'SELECT s.SURVEY, s.SURVEY_CODE, COUNT(*) AS joined_rows, SUM(s.NQ>2) AS good_redshift, SUM(s.NQ>2 AND s.Z>0.02 AND s.Z<0.22 AND s.WMIN<=4861*(1+s.Z) AND s.WMAX>=6584*(1+s.Z)) AS nominal_four_line_envelope FROM G3CGalv10 g JOIN SpecObjv27 s ON g.CATAID=s.CATAID JOIN GaussFitComplexv05 l ON l.SPECID=s.SPECID AND l.CATAID=s.CATAID GROUP BY s.SURVEY,s.SURVEY_CODE'
}
QUERIES.update({
 'gama_nq_redshift':'SELECT COUNT(*) AS n FROM G3CGalv10 g JOIN SpecObjv27 s ON g.CATAID=s.CATAID JOIN GaussFitComplexv05 l ON l.SPECID=s.SPECID AND l.CATAID=s.CATAID WHERE s.SURVEY_CODE=5 AND s.NQ>2 AND s.Z>0.02 AND s.Z<0.22',
 'gama_nominal_envelope':'SELECT COUNT(*) AS n FROM G3CGalv10 g JOIN SpecObjv27 s ON g.CATAID=s.CATAID JOIN GaussFitComplexv05 l ON l.SPECID=s.SPECID AND l.CATAID=s.CATAID WHERE s.SURVEY_CODE=5 AND s.NQ>2 AND s.Z>0.02 AND s.Z<0.22 AND s.WMIN<=4861*(1+s.Z) AND s.WMAX>=6584*(1+s.Z)'
})
def run(item):
 name,q=item;start=time.monotonic()
 request=urllib.request.Request(ENDPOINT,data=urllib.parse.urlencode({'query':q,'format':'csv','nshow':'100','ndownload':'2000','nsov':'1000'}).encode())
 with urllib.request.urlopen(request,timeout=30) as r:b=r.read(150001)
 if len(b)>150000:raise ValueError('Response too large')
 s=b.decode('latin1');m=re.search(r'href="(\.\./tmp/GAMA_[A-Za-z0-9]+\.csv)"',s)
 if not m:
  clean=re.sub(r'\s+',' ',re.sub('<[^>]+>',' ',s))
  return name,{'query':q,'status':'blocked','response_excerpt':clean[-1800:],'runtime_s':time.monotonic()-start}
 url=urllib.parse.urljoin(ENDPOINT,m.group(1))
 with urllib.request.urlopen(url,timeout=15) as r:raw=r.read(100001)
 if len(raw)>100000:raise ValueError('Unexpected aggregate size')
 rows=list(csv.DictReader(io.StringIO(raw.decode('utf-8-sig'))))
 if len(rows)>50:raise ValueError('Unexpected aggregate row count')
 return name,{'query':q,'aggregate_rows':rows,'response_sha256':hashlib.sha256(raw).hexdigest(),'runtime_s':time.monotonic()-start}
if __name__=='__main__':
 start=time.monotonic()
 with ThreadPoolExecutor(max_workers=2) as p:result=dict(p.map(run,QUERIES.items()))
 print(json.dumps({'endpoint':ENDPOINT,'queries':result,'source_rows_downloaded':0,'flux_columns_queried':False,'local_ids_submitted':False,'runtime_s':time.monotonic()-start},indent=2))
