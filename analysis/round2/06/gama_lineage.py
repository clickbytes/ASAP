"""Replay the saved GAMA instrument/covariate aggregate SQL, not outcomes."""
import json
from pathlib import Path
from gama_overlap import run
if __name__=='__main__':
 source=json.loads(Path(__file__).with_name('gama-lineage.json').read_text(encoding='utf-8-sig'))
 print(json.dumps(dict(run((name,r['query'])) for name,r in source.items()),indent=2))
