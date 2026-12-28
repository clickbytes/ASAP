"""Replay saved metadata-only GAMA gate queries; no line/outcome query."""
import json
from pathlib import Path
from gama_overlap import run
if __name__=='__main__':
 out={}
 for name in ('gama-gate.json','gama-petro.json','gama-petro-intersection.json'):
  source=json.loads(Path(__file__).with_name(name).read_text(encoding='utf-8-sig'))
  out[name]=dict(run((k,v['query'])) for k,v in source.items())
 print(json.dumps(out,indent=2))
