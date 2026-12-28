"""Read official static commissioning metadata only; no dataset links followed."""
import collections
import hashlib
from html.parser import HTMLParser
import json
import re
import time
import urllib.request

class Text(HTMLParser):
    def __init__(self):
        super().__init__(); self.parts=[]
    def handle_data(self,data):
        self.parts.append(data)

start=time.perf_counter()
url='https://www.eso.org/sci/activities/instcomm/uves/UVES_comm_ex.html'
with urllib.request.urlopen(url,timeout=25) as response:
    body=response.read(1_000_001)
assert len(body)<=1_000_000
p=Text(); p.feed(body.decode())
text=' '.join(' '.join(p.parts).split())
target=re.search(r'HE\s+0515\s*-4414',text)
assert target
section=text[target.end():]
science,calibrations=section.split('Calibrations for HE',1)
rows=re.findall(r'SCI\s+(\w+)\s+(\d+)\s+([\d.]+)\s+(UVES\.\d{4}-\d{2}-\d{2}T[\d:.]+\.fits)',science)
assert len(rows)==len(set(r[3] for r in rows))
out={'kind':'official_static_commissioning_roster','url':url,'bytes':len(body),
     'sha256':hashlib.sha256(body).hexdigest(),'science_file_records':len(rows),
     'central_setting_record_counts':dict(collections.Counter(r[1] for r in rows)),
     'science_filename_date_range':[min(r[3][5:15] for r in rows),max(r[3][5:15] for r in rows)],
     'calibration_types_present':sorted(set(re.findall(r'\b(BIAS|FF|THA|FMTCHK|ORDEF|STD)\s',calibrations))),
     'limits':['1999 commissioning branch; not identified as paper seven-exposure set',
               'Science file records may represent simultaneous blue/red arms',
               'Central settings are not measured wavelength coverage or GRATING keywords',
               'Roster association is not a calibrated distortion covariance',
               'No dataset link followed, no source metadata rows exported'],
     'runtime_seconds':time.perf_counter()-start}
print(json.dumps(out,indent=2))
