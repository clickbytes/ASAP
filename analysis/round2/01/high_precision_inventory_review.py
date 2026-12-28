"""80-digit proper-time bisection, no imports from the reviewed implementations."""
from decimal import Decimal as D, localcontext
import json
from pathlib import Path
import time

start=time.perf_counter()
root=Path(__file__).resolve().parents[3]
def bisect(fn,lo,hi):
    flo=fn(lo)
    assert flo*fn(hi)<=0
    for _ in range(270):
        mid=(lo+hi)/2
        fm=fn(mid)
        if fm==0:return mid
        if flo*fm<=0:hi=mid
        else:lo,flo=mid,fm
    return (lo+hi)/2

with localcontext() as ctx:
    ctx.prec=80
    a=D(2).ln()/D('4.468'); b=D(2).ln()/D('.704'); p=b/a; r=D('.8')
    def margins(t,s):
        y=(-a*t).exp(); u=s-y; f=r*s
        # Source mass <=1 and parcel survival >= original survival.
        least_added=u*max(y,u)**(p-1) if u>=0 else D(0)
        return [u,1-u,f-(-b*t).exp()-least_added,(-b*t).exp()+u-f]
    saved=json.loads((root/'analysis/round2/inventory.json').read_text())
    boundary=[]
    for case in saved['cases']:
        s=D(str(case['slow_inventory']))
        for pair in case['allowed_proper_gyr']:
            for value in pair:
                if value is None:continue
                t=D(str(value)); index=min(range(4),key=lambda j:abs(margins(t,s)[j]))
                fn=lambda x:margins(x,s)[index]
                exact=bisect(fn,t-D('.000001'),t+D('.000001'))
                err=abs(exact-t)
                assert err<D('1e-8')
                side=[all(v>=0 for v in margins(exact+offset,s)) for offset in [D('-.00000001'),D('.00000001')]]
                assert side[0]!=side[1]
                boundary.append({'S':str(s),'reported_gyr':str(t),'decimal_gyr':str(exact),
                                 'absolute_difference_gyr':str(err),'active_condition_index':index,
                                 'feasible_left_right':side})
    budget=json.loads((root/'analysis/round2/06/conserved-ratio-budget.json').read_text())
    thresholds=[]
    for case in budget['robust_thresholds']:
        er=D(str(case['normalized_ratio_log10_halfwidth_dex']))
        rlo=r*(-er*D(10).ln()).exp()
        closed=bisect(lambda t:(-(b-a)*t).exp()-rlo,D(0),D(10))
        floor=(-a*closed).exp()
        eps=bisect(lambda e:D('.8')*(e*D(10).ln()).exp()-floor,D(0),D(1))
        # For allowed young T after closed, upper-fast feasibility requires
        # S >= (exp(-aT)-exp(-bT))/(1-rlo); its derivative is positive up to pivot.
        pivot=bisect(lambda t:b*(-b*t).exp()-a*(-a*t).exp(),D(0),D(10))
        assert closed<pivot
        for j in range(101):
            t=closed+(pivot-closed)*D(j)/100
            assert ((-a*t).exp()-(-b*t).exp())/(1-rlo)>=floor-D('1e-70')
        original=D(str(case['largest_S_log10_halfwidth_about_0p8_for_young_exclusion_dex']))
        assert abs(eps-original)<D('1e-12')
        assert abs(floor-D(str(case['young_branch_exclusion_S_upper_must_be_less_than'])))<D('1e-12')
        thresholds.append({'ratio_halfwidth_dex':str(er),'S_floor':str(floor),
                           'S_halfwidth_threshold_dex':str(eps),'difference_dex':str(abs(eps-original))})
    result={'kind':'independent_80_digit_proper_time_review','finite_endpoints':boundary,
            'D06_thresholds':thresholds,'precision_decimal_digits':80,
            'scope':'All finite saved P0135 endpoints and all three D06 robust thresholds; not new observations',
            'runtime_seconds':time.perf_counter()-start}
print(json.dumps(result,indent=2))
