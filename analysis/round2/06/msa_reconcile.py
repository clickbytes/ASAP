"""MSA configuration metadata only; never opens spectral products or exports rows."""
import io,json,sys,time,hashlib,urllib.request,urllib.parse,csv,math,re,argparse
from collections import defaultdict
from concurrent.futures import ThreadPoolExecutor
from astropy.io import fits
import ceers_metadata as c

def separation_arcsec(a,b):
 ra1,de1=map(math.radians,a);ra2,de2=map(math.radians,b)
 h=math.sin((de1-de2)/2)**2+math.cos(de1)*math.cos(de2)*math.sin((ra1-ra2)/2)**2
 return math.degrees(2*math.asin(math.sqrt(min(1,h))))*3600

def self_test():
 assert separation_arcsec((0,0),(0,0))==0
 assert abs(separation_arcsec((0,0),(1,0))-3600)<1e-8
 assert separation_arcsec((0,45),(360,45))<1e-8
 return {'coordinate_unit_wrap_checks':3,'passed':True,'synthetic_only':True}

def main():
 start=time.monotonic()
 instrument,pages=c.collect(spec=c.instrument_spec,identity='filename')
 caom,caom_pages=c.collect()
 configs=defaultdict(set)
 for r in instrument:configs[r['msametfl']].add(r['obslabel'])
 with urllib.request.urlopen(c.TACC+'/CEERS_NIRSpec_MSA_master_yield_dr0.7.csv',timeout=15) as response:
  header=response.readline()
  if not header.decode().startswith('MSA_ID,ra,dec,'):raise ValueError('Unreviewed schema')
  raw=response.read(500001)
 if len(raw)>500000:raise ValueError('Unexpected size')
 official={int(r['MSA_ID']):r for r in csv.DictReader(io.StringIO((header+raw).decode()))}
 def check(item):
  name,labels=item
  url='https://mast.stsci.edu/api/v0.1/Download/file?'+urllib.parse.urlencode({'uri':'mast:JWST/product/'+name})
  with urllib.request.urlopen(url,timeout=20) as response:raw=response.read(5000001)
  if len(raw)>5000000:raise ValueError('Unexpected metadata size')
  pointing=int(re.search(r'P([0-9]+)_',next(iter(labels))).group(1))
  with urllib.request.urlopen(f'{c.TACC}/nirspec{pointing}/P{pointing}_Mgrat_custaper.csv',timeout=15) as response:
   apraw=response.read(100001)
  if len(apraw)>100000:raise ValueError('Unexpected aperture size')
  c.aperture_diagnostic(apraw.decode(),pointing)
  strict3={int(r['MPT_ID']) for r in csv.DictReader(io.StringIO(apraw.decode())) if all(float(r[f'px2_{g}'])-float(r[f'px1_{g}'])==3 for g in c.GRATINGS)}
  with fits.open(io.BytesIO(raw)) as hdus:
   data=hdus['SOURCE_INFO'].data
   if not {'source_id','ra','dec'}<=set(data.names):raise ValueError('Missing source metadata')
   source={int(r['source_id']):(float(r['ra']),float(r['dec'])) for r in data}
   if len(source)!=len(data):raise ValueError('Duplicate SOURCE_INFO identity')
   if any(not all(map(math.isfinite,v)) for v in source.values()):raise ValueError('Invalid source coordinate')
   expected={i for i,r in official.items() if r[f'Mgrat_{pointing}']=='True'}
   tokens={int(m.group(1)) for r in caom if 'G140M' in r['filters'] and re.search(rf'-P{pointing}-MR-',r['target_name']) and (m:=re.search(r'_s([0-9]+)_',r['obs_id']))}
   extra=tokens-expected
   both=expected & source.keys();dist=[]
   for i in both:
    dist.append(separation_arcsec(source[i],(float(official[i]['ra']),float(official[i]['dec']))))
   sh=hdus['SHUTTER_INFO'].data
   shutter_ids={int(r['source_id']) for r in sh}
   def shutter_support(ids):
    nod_counts=[]
    for i in ids:
     nod_counts.append(len({int(r['dither_point_index']) for r in sh if int(r['source_id'])==i}))
    return {'source_count':len(ids),'ids_with_shutter_rows':len(ids & shutter_ids),
     'distinct_nod_count_histogram':{str(n):nod_counts.count(n) for n in sorted(set(nod_counts))}}

   return {'pointing':pointing,'metadata_file':name,'raw_sha256':hashlib.sha256(raw).hexdigest(),'bytes':len(raw),
    'source_info_rows':len(data),'distinct_source_ids':len(source),'release_medium_ids':len(expected),
    'release_ids_in_source_info':len(both),'release_ids_missing_from_source_info':len(expected-source.keys()),
    'source_info_ids_without_release_medium_flag':len(source.keys()-expected),
    'strict_three_pixel_metadata_ceiling_rows':len(strict3),
    'strict_three_pixel_configured_nod_support':shutter_support(strict3),
    'aperture_metadata_sha256':hashlib.sha256(apraw).hexdigest(),
    'release_only_shutter_support':shutter_support(expected-tokens),
    'caom_only_shutter_support':shutter_support(extra),
    'caom_extra_tokens_in_configuration':len(extra & source.keys()),
    'caom_extra_tokens_absent_configuration':len(extra-source.keys()),
    'caom_source_tokens_absent_configuration':len(tokens-source.keys()),
    'matched_separation_arcsec_min_max':[min(dist),max(dist)] if dist else None,
    'matched_within_one_arcsec':sum(d<=1 for d in dist),'shutter_metadata_rows':len(sh),
    'science_flux_read':False,'raw_metadata_exported':False}
 with ThreadPoolExecutor(max_workers=3) as pool:out=list(pool.map(check,configs.items()))
 print(json.dumps({'instrument_request':c.instrument_spec(),'caom_request':c.request_spec(),'caom_pages':caom_pages,'yield_metadata_sha256':hashlib.sha256(header+raw).hexdigest(),'instrument_pages':pages,'configuration_diagnostics':sorted(out,key=lambda r:r['pointing']),
 'runtime_s':time.monotonic()-start,'reading_level':'complete SOURCE_INFO coordinate/identifier metadata in memory; no spectra'},indent=2))
if __name__=='__main__':
 parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--self-test',action='store_true');args=parser.parse_args()
 checks=self_test()
 if args.self_test:print(json.dumps(checks))
 else:main()
