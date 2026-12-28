"""P-0142. Apply the original coupled projection to an analytic redshift monopole."""
import argparse
import importlib.util
import json
from pathlib import Path
import time

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
ROUND = ROOT/"analysis/round2"


def load(path):
    spec = importlib.util.spec_from_file_location(path.stem, path)
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


model = load(ROUND/"05/mask-interpolation.py")
white = load(ROUND/"02/verify-mask-drift.py").white
m, p = model.m, model.p
norm = np.linalg.norm
H = 70*31557600/3.0856775814913673e19


def reference(z):
    x = 1+z
    return 10*m.C*H*(1-np.sqrt(.3*x+.7/x**2))


def projected(y, design):
    x = design/norm(design, axis=0)
    q,r = np.linalg.qr(x, mode="reduced")
    assert np.min(np.abs(np.diag(r))) > 1e-10
    return y-q@(q.T@y)


def examine(angular, velocity, ya, yv, cells, background, correction):
    """Three columns of signals share one projection: T, g and B."""
    n = len(cells)
    ca = (2*cells[:, None]+np.arange(2)).ravel()
    zeros = np.zeros(2*n)
    a = white(np.column_stack((angular,ya,zeros,zeros)),ca,100.,3.2)
    v = white(np.column_stack((velocity,yv,correction,background)),cells,1.,.1)
    mat = np.vstack((a,v))
    design, y = mat[:,:-3], mat[:,-3:]
    assert design.shape == (3*n,12)
    residual = projected(y,design)
    t,g,b = residual.T
    assert norm(g-b)<1e-8
    expanded = np.column_stack((design,y[:,1]))
    expanded_result = projected(np.column_stack((y,y[:,0]+y[:,1])),expanded)
    fixed, null_g, null_b, restored = expanded_result.T
    assert max(norm(null_b),norm(null_g),norm(fixed-restored)) < 1e-8
    assert min(norm(t),norm(g)) > 1e-12
    response = float(t@g/norm(t))
    # Independent covariance inverse and normalized normal equations from P-0137.
    # Recover the inner product separately by the polarization identity.
    more_a = np.column_stack((angular,zeros))
    more_v = np.column_stack((velocity,correction))
    alt = []
    for A,V,x,w in [(angular,velocity,ya,yv), (angular,velocity,zeros,background),
                    (angular,velocity,ya,yv+correction), (more_a,more_v,ya,yv),
                    (more_a,more_v,zeros,background)]:
        value,rank,_ = m.joint(A,V,x,w,ca,cells,1.,True)
        assert rank==A.shape[1]
        alt.append(value)
    secondary = (alt[2]**2-alt[0]**2-alt[1]**2)/(2*alt[0])
    errors = abs(np.array(alt+[secondary])-np.array([norm(t),norm(b),norm(t+g),norm(fixed),norm(null_b),response]))
    assert max(errors)<1e-8 and alt[4]<1e-8
    return dict(n=int(n),rank=design.shape[1],expanded_rank=expanded.shape[1],
                template=float(norm(t)),pure_background=float(norm(b)),naive_restoration=float(norm(t+g)),
                adjusted_template=float(norm(fixed)),adjusted_background=float(norm(null_b)),
                adjusted_invariance_error=float(norm(fixed-restored)), signed_cosine=response/float(norm(g)),
                absolute_response=abs(response),max_projection_disagreement=float(max(errors)))


def controls():
    z = np.linspace(.1,1.,50)
    knots = np.array([.1,.3,.5,.75,1.])
    hats = m.hats(z,knots)
    B = reference(z)
    g = B-hats@reference(knots)
    rng = np.random.default_rng(142)
    angular = np.column_stack((rng.normal(size=(100,7)),np.zeros((100,5))))
    velocity = np.column_stack((rng.normal(size=(50,3)),np.zeros((50,4)),hats))
    cells = np.arange(50)%6
    ya,yv = rng.normal(size=100),rng.normal(size=50)
    q = rng.normal(size=12)
    first = examine(angular,velocity,ya,yv,cells,B,g)
    injected = examine(angular,velocity,ya+angular@q,yv+velocity@q,cells,B,g)
    for k in ("template","pure_background","naive_restoration","adjusted_template","absolute_response"):
        assert abs(first[k]-injected[k])<1e-9
    assert np.allclose(m.hats(knots,knots),np.eye(5))
    return dict(nuisance_invariance=True,hat_identity=True,analytic_null=True,second_projection=True)


def score():
    manifest,path,grid = p.read_and_validate_manifest(p.DEFAULT_MANIFEST)
    obs,_ = p.prepare_metadata(p.read_metadata_tsv(path))
    obs["chi"] = p.dimensionless_comoving_distances(obs["z"])
    directions = np.stack([p.radec_to_unit(a,d) for a,d in zip(obs["ra_deg"],obs["dec_deg"],strict=True)])
    old = json.loads((ROUND/"05/mask-interpolation.json").read_text())["cases"]
    known = {(r["offset"],r["axis"]):r["alternative_linked_norm"] for r in old}
    results = []
    for offset,A in p.load_p0077_surfaces(grid).items():
        V = {**A,"rate":np.full((5,5),np.nan)}
        for row in json.loads(grid.read_text())["curvature"]:
            if row["displacement_c_over_H0"] == offset:
                z = row["base_redshift"]
                i,j = np.searchsorted(A["z"],z),np.searchsorted(A["alpha_deg"],row["angle_degrees"])
                V["rate"][i,j] = m.C*row["redshift_drift_per_decade"]/(1+z)
        assert np.isfinite(V["rate"]).all()
        for name,axis in p.AXES:
            angle = np.degrees(np.arccos(np.clip(directions@axis,-1,1)))
            keep = (angle>=30-1e-12)&(angle<=150+1e-12)
            sub = {k:v[keep] for k,v in obs.items()}
            N,ya,yv,n = model.signals(sub,axis,A,V,True)
            cells = p.cell_ids(sub["ra_deg"],sub["dec_deg"])
            hats = m.hats(sub["z"],A["z"])
            angular = np.column_stack((N,np.zeros((2*len(n),5))))
            velocity = np.column_stack((-10*m.C/m.U*n,np.zeros((len(n),4)),hats))
            B = reference(sub["z"])
            g = B-hats@reference(A["z"])
            row = examine(angular,velocity,ya,yv,cells,B,g)
            assert abs(row["template"]-known[offset,name])<1e-8
            results.append(dict(offset=offset,axis=name,**row))
    assert len(results)==len(known)==12
    for name,_ in p.AXES:
        left,right = [row for row in results if row["axis"]==name]
        assert abs(left["pure_background"]-right["pure_background"])<1e-8
    return dict(metadata_sha256=manifest["metadata_file"]["sha256"],cases=results,
                masks_background_at_least_three=sum(row["pure_background"]>=3 for row in results if row["offset"]==.1),
                naive_crossings=sum(row["template"]<3<=row["naive_restoration"] for row in results))


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--score",action="store_true")
    args = parser.parse_args()
    start=time.perf_counter()
    out = dict(protocol="P-0142",scope="synthetic signals, no observed drifts",controls=controls())
    if args.score:
        out.update(score())
    out["runtime_seconds"]=time.perf_counter()-start
    print(json.dumps(out,indent=2,allow_nan=False))
