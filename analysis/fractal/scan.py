#!/usr/bin/env python3
"""Finite exhaustive scan of monomial products and radial-scalar inverse controls.
Requires Python 3 and numpy. All numerical cases are synthetic/analytic.
Run from any directory: python scan.py --out output --permutations
"""
import argparse, csv, gzip, itertools, json, math
from collections import Counter
from fractions import Fraction
from pathlib import Path
import numpy as np

NAMES = ['r','M','rho_star','g','E_t','v_g','omega_g','tau_g','G_n','c','H','T']
PRIMITIVES = ['r','M','G_n','c','H','T']
POWERS = (-2,-1,1,2)

def matrices(n):
    # Doubled exact exponents in primitive bases (r,M,G_n,c,H,T).
    # rho_star=M/r^n: density up to the unit n-ball volume.
    b = np.array([
        [2,0,0,0,0,0], [0,2,0,0,0,0], [-2*n,2,0,0,0,0],
        [-2*(n-1),2,2,0,0,0],[-2*n,2,2,0,0,0],
        [-(n-2),1,1,0,0,0],[-n,1,1,0,0,0],[n,-1,-1,0,0,0],
        [0,0,2,0,0,0],[0,0,0,2,0,0],[0,0,0,0,2,0],[0,0,0,0,0,2]
    ],dtype=np.int64)
    # Primitive dimensions: L, mass, time. G_n=L^n mass^-1 time^-2.
    primitive_dim = np.array([[1,0,0],[0,1,0],[n,-1,-2],[1,0,-1],[0,0,-1],[0,0,1]],dtype=np.int64)
    return b, b @ primitive_dim, primitive_dim

def canonical(v):
    v = tuple(int(x) for x in v)
    if not any(v):return v
    d=math.gcd(*v); v=tuple(x//d for x in v)
    return tuple(-x for x in v) if next(x for x in v if x)!=abs(next(x for x in v if x)) else v

def expr(indices,powers):
    return ' '.join(f'{NAMES[j]}^{int(p)}' for j,p in zip(indices,powers))

def scan(out, write_permutations):
    combinations = {k:list(itertools.combinations(range(12),k)) for k in range(3,7)}
    power_sets = {k:np.array(list(itertools.product(POWERS,repeat=k)),dtype=np.int64) for k in range(3,7)}
    perm_counts={}
    # Ordered permutations are physically redundant for commutative monomials,
    # but enumerated explicitly once (same ordered indices in each spatial model).
    with gzip.open(out/'ordered_permutations.tsv.gz','wt',encoding='utf-8',newline='') if write_permutations else open('/dev/null','w') as f:
        f.write('k\tordered_variables\n')
        for k in range(3,7):
            count=0
            for p in itertools.permutations(range(12),k):
                if write_permutations:f.write(f'{k}\t'+','.join(NAMES[j] for j in p)+'\n')
                count+=1
            assert count==math.perm(12,k)
            perm_counts[k]=count
    results={}
    with open(out/'subset_summary.tsv','w',encoding='utf-8',newline='') as sf, gzip.open(out/'dimensionless_products.tsv.gz','wt',encoding='utf-8',newline='') as mf:
        sw=csv.writer(sf,delimiter='\t');mw=csv.writer(mf,delimiter='\t')
        sw.writerow(['space_n','k','variables','tested_exponent_assignments','dimensionless','identities','scale_invariant_all_D_nonidentity','single_D_root_in_0_n','no_root_in_0_n'])
        mw.writerow(['space_n','k','monomial','class','p_compactness','q_Hr_over_c','s_HT','scale_slope_intercept','scale_slope_coefficient_D','root_D'])
        for n in range(3,7):
            b,dim,pdim=matrices(n); assert np.linalg.matrix_rank(b)==6 and np.linalg.matrix_rank(dim)==3
            per_k={}; root_hist=Counter(); physical_rays=set(); raw_physical_exponents=set(); identity_rays=set(); root_groups={}
            for k,subsets in combinations.items():
                total=Counter();ps=power_sets[k]
                for inds in subsets:
                    dim_ok=np.all(ps @ dim[list(inds)] ==0,axis=1)
                    valid=ps[dim_ok]; reduced=valid @ b[list(inds)]
                    local=Counter(tested=len(ps),dimensionless=len(valid))
                    for powers,row in zip(valid,reduced):
                        p2=int(row[1]);s2=int(row[5]);q2=int(row[4])-s2
                        # Every dimensionless product reduces to C^p U^q A^s.
                        expected=np.array([-(n-2)*p2+q2,p2,p2,-2*p2-q2,q2+s2,s2])
                        assert np.array_equal(row,expected), (n,inds,powers,row,expected)
                        p,q,s=[Fraction(x,2) for x in (p2,q2,s2)]
                        root=None
                        if not np.any(row):
                            kind='identity'; full=np.zeros(12,dtype=int);full[list(inds)]=powers;identity_rays.add(canonical(full))
                        else:
                            ray=canonical([p2,q2,s2]); physical_rays.add(ray);raw_physical_exponents.add((p2,q2,s2))
                            if p2==0 and q2==0:kind='scale_invariant_all_D_nonidentity'
                            elif p2==0:kind='no_root_in_0_n'
                            else:
                                root=Fraction(n-2)-Fraction(q2,p2)
                                if 0<=root<=n:
                                    kind='single_D_root_in_0_n';root_hist[str(root)]+=1;root_groups.setdefault(str(root),set()).add(ray)
                                else:kind='no_root_in_0_n'
                        local[kind]+=1
                        mw.writerow([n,k,expr(inds,powers),kind,str(p),str(q),str(s),str(q-(n-2)*p),str(p),'' if root is None else str(root)])
                    total.update(local)
                    sw.writerow([n,k,','.join(NAMES[j] for j in inds),*[local[x] for x in ('tested','dimensionless','identity','scale_invariant_all_D_nonidentity','single_D_root_in_0_n','no_root_in_0_n')]])
                assert total['tested']==math.comb(12,k)*4**k
                assert total['dimensionless']==sum(total[x] for x in ('identity','scale_invariant_all_D_nonidentity','single_D_root_in_0_n','no_root_in_0_n'))
                per_k[k]=dict(combinations=len(subsets),ordered_permutations=perm_counts[k],**total)
            results[n]={'rank_of_dimensions':3,'rank_of_primitive_dependencies':6,'dimensionless_basis':['C=G_n*M/(c^2*r^(n-2))','U=H*r/c','A=H*T'],'per_k':per_k,'root_histogram_raw':dict(sorted(root_hist.items(),key=lambda x:Fraction(x[0]))),'root_histogram_distinct_reduced_rays':{k:len(v) for k,v in sorted(root_groups.items(),key=lambda x:Fraction(x[0]))},'distinct_nonidentity_exponent_triples':len(raw_physical_exponents),'distinct_nonidentity_rays_modulo_power_and_inverse':len(physical_rays),'distinct_identity_rays_modulo_power_and_inverse':len(identity_rays)}
    return {'variables':NAMES,'primitives':PRIMITIVES,'exponents':POWERS,'permutations_once':sum(perm_counts.values()),'unique_subsets':sum(map(len,combinations.values())),'tested_total_over_spatial_models':sum(v['tested'] for x in results.values() for v in x['per_k'].values()),'models':results}

# f(r), f'(r), f''(r). All profiles synthetic; units chosen consistently.
def profiles():
    return {
        'quadratic':(lambda r:r*r,lambda r:2*r,lambda r:2),
        'linear':(lambda r:r,lambda r:1,lambda r:0),
        'inverse':(lambda r:1/r,lambda r:-1/r**2,lambda r:2/r**3),
        'power_1.7':(lambda r:r**1.7,lambda r:1.7*r**.7,lambda r:1.19*r**-.3),
        'log':(lambda r:math.log(r),lambda r:1/r,lambda r:-1/r**2),
        'exp_decay':(lambda r:math.exp(-r/4),lambda r:-math.exp(-r/4)/4,lambda r:math.exp(-r/4)/16),
        'cubic':(lambda r:r**3,lambda r:3*r*r,lambda r:6*r)
    }

def inverse_center(x,grad,hess):
    if np.linalg.norm(grad)<1e-14:return None
    u=grad/np.linalg.norm(grad)
    lam=(np.trace(hess)-u@hess@u)/(len(x)-1)
    if abs(lam)<1e-14:return None
    return x-grad/lam

def finite_diff(f,x,step):
    n=len(x); eye=np.eye(n)*step;v=f(x);grad=np.zeros(n);hes=np.zeros((n,n))
    for i in range(n):
        grad[i]=(f(x+eye[i])-f(x-eye[i]))/(2*step)
        hes[i,i]=(f(x+eye[i])-2*v+f(x-eye[i]))/step**2
        for j in range(i):
            hes[i,j]=hes[j,i]=(f(x+eye[i]+eye[j])-f(x+eye[i]-eye[j])-f(x-eye[i]+eye[j])+f(x-eye[i]-eye[j]))/(4*step**2)
    return grad,hes

def radial_controls(out):
    rng=np.random.default_rng(20261210); rows=[]
    with open(out/'radial_inverse.tsv','w',newline='',encoding='utf-8') as f:
        w=csv.writer(f,delimiter='\t');w.writerow(['n','profile','radius','trial','analytic_relative_error','finite_difference_relative_error','contaminated_gradient_relative_error'])
        for n in range(3,7):
            for label,(fn,fp,fpp) in profiles().items():
                for r in (.3,1,3,10,30):
                    for trial in range(20):
                        u=rng.normal(size=n);u/=np.linalg.norm(u);center=rng.normal(size=n);x=center+r*u
                        g=fp(r)*u; h=fpp(r)*np.outer(u,u)+fp(r)/r*(np.eye(n)-np.outer(u,u))
                        found=inverse_center(x,g,h); exact=np.linalg.norm(found-center)/r
                        gf,hf=finite_diff(lambda y:fn(np.linalg.norm(y-center)),x,r*1e-4)
                        finite=np.linalg.norm(inverse_center(x,gf,hf)-center)/r
                        # An unmodeled, fixed 10% gradient contaminant: no change in Hessian.
                        v=rng.normal(size=n);v/=np.linalg.norm(v); bad=inverse_center(x,g+.1*np.linalg.norm(g)*v,h)
                        contaminated=float('inf') if bad is None else np.linalg.norm(bad-center)/r
                        assert exact<1e-10 and finite<1e-4,(n,label,r,exact,finite)
                        rows.append((exact,finite,contaminated));w.writerow([n,label,r,trial,exact,finite,contaminated])
    vals=np.array(rows); assert inverse_center(np.zeros(3),np.zeros(3),np.eye(3)) is None
    # Linear plane field: gradient exists but transverse Hessian is zero: center undefined.
    assert inverse_center(np.zeros(3),np.ones(3),np.zeros((3,3))) is None
    return {'tests':len(rows),'analytic_max_relative_error':float(vals[:,0].max()),'finite_difference_max_relative_error':float(vals[:,1].max()),'finite_difference_median_relative_error':float(np.median(vals[:,1])),'contaminated_10pct_gradient_error_percentiles_2p5_50_97p5':np.quantile(vals[:,2],[.025,.5,.975]).tolist(),'constant_field_and_plane_gradient_controls':'no identifiable center','note':'Exact radial symmetry and flat Euclidean slice; 10% gradient contamination is synthetic, not an observational uncertainty estimate.'}

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--out',type=Path,default=Path('output'));ap.add_argument('--permutations',action='store_true');args=ap.parse_args();args.out.mkdir(parents=True,exist_ok=True)
    res=scan(args.out,args.permutations);res['radial_inverse']=radial_controls(args.out)
    res['spatial_scaling_table']=[{'n':n,'D_constant_g':n-1,'D_constant_gravity_timescale':n,'D_log_potential':n-2,'exterior_accel_power':1-n} for n in range(3,7)]
    (args.out/'summary.json').write_text(json.dumps(res,indent=2,ensure_ascii=False)+'\n',encoding='utf-8');print(json.dumps(res,indent=2))
if __name__=='__main__':main()
