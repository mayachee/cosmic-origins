"""Generate study tables from scratch. Normal run takes around half a minute."""
import csv
from pathlib import Path
from scipy.optimize import brentq
from model import run,TARGET,Y0,GREF
out=Path(__file__).parent

def calc(*args,**kwargs):
    r=run(*args,**kwargs)
    assert r['energy_residual']<2.e-6 and r['charge_residual']<2.e-6
    assert r['final_parent_fraction']<1.e-10
    return r

def save(file,rows):
    with (out/file).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader()
        w.writerows(rows)

if __name__=='__main__':
    ref=3.6e-6
    # Calibrate one CP bias at the large-mixing endpoint and hold it fixed.
    bias=TARGET/Y0*calc(ref,9e-5)['entropy_gain']
    print('Fixed CP bias',bias)
    scan=[calc(e,bias) for e in (3.6e-7,6e-7,1.2e-6,2.4e-6,ref)]
    save('mixing.csv',scan)
    print('Baryon yield change in percent (high vs low mixing)',100*(scan[-1]['YB']/scan[0]['YB']-1))
    print('Argon factor',scan[-1]['sigma_Ar_cm2']/scan[0]['sigma_Ar_cm2'])
    for r in scan: print(r['eps'],r['YB'],r['ratio'],r['sigma_Ar_cm2'])
    rows=[]
    for ep in (scan[0]['eps'],ref):
        for g in (.03,.04,.05,.06,.07,GREF):
            rows.append(calc(ep,bias,g=g))
        def target(g):
            return calc(ep,bias,g=g)['symmetric_fraction']-.01
        gcrit=brentq(target,.045,.080,xtol=2e-7)
        print('1% symmetric fraction at',ep,gcrit)
        rows.append(calc(ep,bias,g=gcrit))
    save('annihilation.csv',rows)
    variants=[]
    for opts in [dict(tdc=.4),dict(tdc=.2),dict(xi=.25),dict(xi=.75),
                 dict(rate_scale=2),dict(y0=.5*Y0),dict(bias=0.)]:
        for ep in (scan[0]['eps'],ref):
            variants.append(calc(ep,**(dict(bias=bias)|opts)))
        print(opts,variants[-2]['YB'],variants[-1]['YB'],variants[-1]['ratio'])
    save('variations.csv',variants)
    checks=[]
    for ep in (scan[0]['eps'],ref):
        for g in (GREF,.05):
            base=calc(ep,bias,g=g)
            for opts in [dict(method='BDF',tol=2.e-9),dict(switch=.185),dict(end=.025)]:
                test=calc(ep,bias,g=g,**opts)
                errY=abs(test['YB']/base['YB']-1)
                errR=abs(test['ratio']/base['ratio']-1)
                print('validation',ep,g,opts,errY,errR)
                checks.append(dict(eps=ep,gD=g,settings=str(opts),relative_yield_shift=errY,relative_ratio_shift=errR))
                assert errY<2e-5 and errR<.005
    save('validation.csv',checks)
    print('All checks passed')
