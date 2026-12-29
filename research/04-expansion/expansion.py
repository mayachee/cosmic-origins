"""Nine simultaneous string-frame directions. Toy discrete one-way pair removal.
Integrate u = phi_initial - phi_shifted. See README.md for units and limitations.
"""
import numpy as np
from math import exp,sqrt
from pathlib import Path
import csv
from bound import interval
OUT=Path(__file__).resolve().parent
def run(a,thresholds,eta=1.,du=.05,end=14.,extra=0.):
    # Exponential thresholds implement independent unit Poisson clocks in
    # integrated hazard. All pending directions have the same hazard.
    n=len(thresholds)
    x=np.zeros((n,9)); p=np.zeros_like(x)
    hazard=np.zeros(n); u=0.
    worst=0.
    def fields(x,p,clear,t):
        # For wrapped directions x=p=0. Each has E=4, P=0.
        k=2*(1+eta)*np.exp(-x)
        pressure=k*clear
        energy=4+(k-2*(1+eta))*clear
        total=energy.sum(axis=1)+extra
        D=1-(p*p).sum(axis=1)
        assert (D>0).all()
        rate=2*a*exp(-t/2)*np.sqrt(D/total)
        return 0.5*D[:,None]*(pressure/total[:,None]-p),rate,total/D
    while u<end-1e-8:
        active=hazard[:,None]>=thresholds
        dp,rate,B=fields(x,p,active,u)
        # Midpoint rule, including events that crossed before the midpoint.
        half=hazard+.5*du*rate
        cm=half[:,None]>=thresholds
        xm=x+.5*du*p
        # Start-of-step pressure for directions whose events round to this step.
        dp+=((cm&~active)*((1+eta)/B[:,None]))
        pm=p+.5*du*dp
        dpm,rm,Bm=fields(xm,pm,cm,u+du/2)
        x+=du*pm
        p+=du*dpm
        hazard+=du*rm
        u+=du
        worst=max(worst,float(B.max()-36-extra),float((4*(~active).sum(axis=1)+extra-B).max()))
    count=(hazard[:,None]>=thresholds).sum(axis=1)
    radii=np.exp(x)
    print('maximum absolute B bound overrun:',worst,flush=True)
    assert np.all(x>=-1.e-14) and worst<.0001
    assert np.all((x>0).sum(axis=1)<=count)
    return count,radii,hazard
def summarize(a,eta,du,end,count,R,extra):
    raw=a
    a=a*6/sqrt(36+extra)
    n=len(count)
    lo,hi=interval(a)
    p3=np.mean(count==3); p0=np.mean(count==0)
    tail=6*a*exp(-end/2)
    assert lo-tail-5/sqrt(4*n)<p3<hi+tail+5/sqrt(4*n)
    assert abs(p0-exp(-6*a*(1-exp(-end/2))))<5/sqrt(4*n)
    row=dict(a=raw,effective_strength=a,extra=extra,eta=eta,step=du,end_u=end,runs=n,P0_exact_at_end=exp(-6*a*(1-exp(-end/2))),
             exact_lower_P3_infinite=lo,exact_upper_P3_infinite=hi,tail_upper=tail,
             exactly_three_over_2=np.mean((R>2).sum(axis=1)==3),
             exactly_three_over_5=np.mean((R>5).sum(axis=1)==3),
             exactly_three_over_10=np.mean((R>10).sum(axis=1)==3),
             mean_count=count.mean(),mode=np.bincount(count,minlength=10).argmax())
    row.update({'P'+str(i):float(np.mean(count==i)) for i in range(10)})
    return row
def main():
    # Common random numbers across parameter choices. Rows are paired.
    rng=np.random.default_rng(310729)
    events=rng.exponential(size=(12000,9))
    rows=[]
    for a,eta,du,end,extra in [(a,1.,.05,14.,0.) for a in [.05,.1,.2,.3,.45,.6,.8,1.,1.5,2.]]+[(.6,0.,.05,14.,0.),(.6,1.,.025,14.,0.),(.6,1.,.05,20.,0.),(.6,1.,.05,14.,36.),(.6,1.,.05,14.,108.)]:
        k,R,h=run(a,events,eta,du,end,extra)
        row=summarize(a,eta,du,end,k,R,extra)
        rows.append(row)
        print(a,eta,du,end,extra,'zero, P3, mode, P(3 radii > 2,5,10)',*[round(row[key],5) for key in ['P0','P3','mode','exactly_three_over_2','exactly_three_over_5','exactly_three_over_10']],flush=True)
    with (OUT/'runs.csv').open('w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
if __name__=='__main__':
    main()
