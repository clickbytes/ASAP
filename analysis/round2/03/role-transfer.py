"""Catalogue role semantics and agreement bounds; no chemical outcomes."""
import argparse,hashlib,json
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
p=argparse.ArgumentParser();p.add_argument('stage',type=Path);a=p.parse_args()
path=a.stage/'group.dat'
assert hashlib.sha256(path.read_bytes()).hexdigest()=='97e61f3efa73eca4a0c9872529f6aba69e05e007aaf8d84628547f9607ce8df7'
g=np.loadtxt(path,usecols=[0,4,6,10]);ptr=g[:,3].astype(int)
maximum=np.full(len(g),-np.inf);np.maximum.at(maximum,ptr,g[:,1])
roots=np.flatnonzero(maximum>-np.inf);valid=roots[ptr[roots]==roots]
ties=np.bincount(ptr[g[:,1]==maximum[ptr]],minlength=len(g))
matrix=json.loads((HERE.parent/'06/gama-role-matrix.json').read_text())['selected_role_matrix']['aggregate_rows']
n=sum(int(r['n']) for r in matrix)
disagree=sum(int(r['n']) for r in matrix if r['iterative']!=r['brightest'])
both=sum(int(r['n']) for r in matrix if r['iterative']==r['brightest']=='1')
stable=sum(int(r['n']) for r in matrix if r['iterative']==r['brightest']==r['light'])
print(json.dumps({'kind':'outcome-blind catalogue role transfer review',
    'SDSS_selfroot_labels':len(valid),'SDSS_nonselfroot_labels':len(roots)-len(valid),
    'SDSS_selfroot_fainter_than_label_member':int((g[valid,1]<maximum[valid]).sum()),
    'SDSS_selfroot_Psat_ge_half':int((g[valid,2]>=.5).sum()),
    'SDSS_selfroot_labels_with_tied_maximum_luminosity':int((ties[valid]>1).sum()),
    'GAMA_selected_grouped_rows':n,'GAMA_iterative_brightest_disagreements':disagree,
    'GAMA_iterative_brightest_agreement_rows':n-disagree,
    'GAMA_iterative_brightest_agreement_fraction':(n-disagree)/n,
    'GAMA_central_under_both_definitions':both,'GAMA_all_three_stable_role_rows':stable,
    'GAMA_all_three_stable_role_fraction':stable/n,
    'bounds_are_catalogue_definition_agreement_not_physical_central_accuracy':True,
    'no_new_outcome_access':True},indent=2))
