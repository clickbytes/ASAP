"""Cross-fitted value of retaining both readings, with stopping when anticipated gain is nonpositive."""
import hashlib
import json
import numpy as np
from sklearn.tree import DecisionTreeRegressor

from analysis import ROOT, SEED, paired
from balmer import acquisition_probability
from refit import load_refits
from replication import difference, features


def errors(f,train):
    b=difference(f,2.5)
    b-=np.median(b[train])
    c=(f.new_y-f.A).to_numpy()
    c=c-np.nanmedian(c[train])
    move=np.where(np.isfinite(c),c-b,0)
    denom=(move[train]**2).sum()
    w=float(np.clip(-(b[train]*move[train]).sum()/denom,0,1)) if denom else 0
    return b, b+w*move, w


def main():
    f,_=load_refits()
    train=(f.RA.between(125,145)&(f.Z<.12)).to_numpy()
    ps=np.unique(f.plate[train])
    out_of_fold=np.full(len(f),np.nan)
    for k in range(5):
        val=train&f.plate.isin(ps[k::5]).to_numpy()
        b,c,_=errors(f,train&~val)
        out_of_fold[val]=(b*b-c*c)[val]
    assert np.isfinite(out_of_fold[train]).all()
    tree=DecisionTreeRegressor(max_depth=2,min_samples_leaf=25,random_state=SEED).fit(features(f)[train],out_of_fold[train])
    b,c,w=errors(f,train)
    results=dict(plan_sha256=hashlib.sha256((ROOT/"LACZENIE.md").read_bytes()).hexdigest(),weight=w,
                 train_n=int(train.sum()),oof_gain=float(np.mean(out_of_fold[train])))
    for name,m in [("low",f.Z<.12),("high",f.Z>=.12)]:
        use=((f.RA.between(165,195)|f.RA.between(205,230))&m).to_numpy()
        blocks=f.plate[use].to_numpy()
        score=tree.predict(features(f)[use])
        n=min(int(use.sum()//4),int((score>0).sum()))
        weights=acquisition_probability(score,n) if n else np.zeros(len(score))
        simple=acquisition_probability(-f.HB_EW[use].to_numpy(),n) if n else np.zeros(len(score))
        base=b[use]**2
        diff=c[use]**2-base
        learned=base+weights*diff
        fixed=base+simple*diff
        random=base+n/len(base)*diff
        results[name]=dict(n=len(base),purchased=n,positive_leaves_n=int((score>0).sum()),
            learned_vs_stop=paired(learned,base,blocks),simple_vs_stop=paired(fixed,base,blocks),
            learned_vs_simple=paired(learned,fixed,blocks),learned_vs_random=paired(learned,random,blocks),
            rmse={k:float(np.sqrt(v.mean())) for k,v in dict(stop=base,learned=learned,simple=fixed,random=random).items()})
    results["both_passed"]=all(results[k]["learned_vs_stop"]["estimate"]>.01 and results[k]["learned_vs_stop"]["ci95"][0]>0
                              for k in ("low","high"))
    (ROOT/"laczenie.json").write_text(json.dumps(results,indent=2,allow_nan=False),encoding="utf-8")
    print(json.dumps(results,indent=1))


if __name__=="__main__":
    main()
