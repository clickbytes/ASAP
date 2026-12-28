"""Metadata centre-choice disagreement: exact query replay or saved arithmetic."""
import json,sys
from pathlib import Path
from gama_overlap import run
HERE=Path(__file__).resolve().parent
if __name__=='__main__':
 a=json.loads((HERE/'gama-role-matrix.json').read_text(encoding='utf-8-sig'))
 b=json.loads((HERE/'gama-role-support.json').read_text(encoding='utf-8-sig'))
 if '--live' in sys.argv:
  print(json.dumps({file:{k:dict([run((k,v['query']))])[k] for k,v in x.items() if isinstance(v,dict) and 'query' in v} for file,x in [('matrix',a),('support',b)]},indent=2))
 else:
  rows=a['selected_role_matrix']['aggregate_rows'];n=sum(int(r['n']) for r in rows);assert n==70002
  counts={k:sum(int(r['n']) for r in rows if r[k]=='1') for k in ('iterative','brightest','light')}
  pairs={f'{x}_vs_{y}':sum(int(r['n']) for r in rows if r[x]!=r[y]) for x,y in [('iterative','brightest'),('iterative','light'),('brightest','light')]}
  stable=sum(int(r['n']) for r in rows if r['iterative']==r['brightest']==r['light'])
  assert all(counts[k]==int(b['central_unique_groups']['aggregate_rows'][0][k]) for k in counts)
  assert n==int(b['role_validity']['aggregate_rows'][0]['n'])
  print(json.dumps({'grouped_rows':n,'central_counts':counts,'pairwise_object_role_disagreements':pairs,'stable_role_rows':stable,'role_sensitive_rows':n-stable,'assertions_passed':True,'outcomes_accessed':False},indent=2))
