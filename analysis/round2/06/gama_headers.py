"""GAMA public FITS header-only access; never reads catalogue rows."""
import urllib.request,json,time,hashlib
from concurrent.futures import ThreadPoolExecutor
BASE='https://www.gama-survey.org/dr4/data/cat/'
FILES=['GroupFinding/v10/G3CGalv10.fits','SpecLineSFR/v05/GaussFitComplexv05.fits','SpecCat/v27/SpecObjv27.fits']
def check(name):
 u=BASE+name;pos=0;allbytes=b'';headers=[]
 for ext in range(2):
  cards=[]
  for _ in range(64):
   req=urllib.request.Request(u,headers={'Range':f'bytes={pos}-{pos+2879}'})
   with urllib.request.urlopen(req,timeout=15) as r:
    if r.status!=206 or not r.headers.get('Content-Range','').startswith(f'bytes {pos}-{pos+2879}/'):raise ValueError('Range not honored; body not read')
    b=r.read(2880)
   if len(b)!=2880:raise ValueError('Short header block')
   allbytes+=b;pos+=2880;cs=[b[i:i+80].decode('ascii') for i in range(0,2880,80)];cards+=cs
   if any(c[:8].strip()=='END' for c in cs):break
  else:raise ValueError('Header too large')
  values={c[:8].strip():c[10:].split('/')[0].strip().strip("'").strip() for c in cards if c[8:10]=='= '}
  if ext==0 and int(values.get('NAXIS','-1'))!=0:
   if values.get('VOTMETA')!='T' or int(values['NAXIS'])!=1 or int(values['BITPIX'])!=8:raise ValueError('Unexpected primary payload')
   pos+=((int(values['NAXIS1'])+2879)//2880)*2880 # skip declared VOTable metadata payload without reading it
  headers.append(values)
 return {'url':u,'header_bytes':len(allbytes),'header_sha256':hashlib.sha256(allbytes).hexdigest(),'declared_rows':int(headers[1]['NAXIS2']),'declared_columns':int(headers[1]['TFIELDS']),'column_names':[v for k,v in headers[1].items() if k.startswith('TTYPE')],'rows_read':0}
if __name__=='__main__':
 t=time.monotonic()
 with ThreadPoolExecutor(max_workers=3) as p:out=list(p.map(check,FILES))
 print(json.dumps({'metadata':out,'runtime_s':time.monotonic()-t,'catalogue_rows_read':0},indent=2))
