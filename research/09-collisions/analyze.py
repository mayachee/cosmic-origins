from run import *
from math import sqrt,exp,hypot
import numpy as np,csv
from scipy.integrate import quad
from scipy.optimize import minimize_scalar
def read(f):
    a=np.genfromtxt(f,delimiter=',',names=True)
    return np.sort(a,order='id') if 'id' in a.dtype.names else a
def readrun(label,g,tag=''):
    return read(f'runs/{tag}{label}_{g}.csv')
def save(f,rows):
    with open(f,'w',newline='') as h:
        w=csv.DictWriter(h,fieldnames=rows[0].keys())
        w.writeheader();w.writerows(rows)
def passes(a,d):return (a['large']==d)&(a['small']==9-d)
def vals(d,x,k=.25):
    n=9-d;c=k*sqrt(n)/3
    return (8*d*c/n+(8*c*c+2*(n-4)*x*x-2*(d-1)*x)/hypot(c,x))/sqrt(1+x)
def qmax(d):
    # Compact domain for 3 and 4. Outside it the numerator is positive.
    j=(d-1)/(5-d)
    opt=minimize_scalar(lambda x:vals(d,x),bounds=[0,j],method='bounded',options={'xatol':1e-14})
    assert opt.fun<0 and all(vals(d,x)>=opt.fun-1e-9 for x in np.linspace(0,j,2001))
    return -opt.fun
def hazard(k):
    f=lambda u:18*u**4/((k*u*u)**2+(1-u*u)**2)**.25
    h=quad(f,0,1,epsabs=1e-11,epsrel=1e-11)[0]
    h2=quad(lambda r:18*r**(-5)/((r*r-1)**2+k*k)**.25,1,np.inf)[0]
    assert abs(h-h2)<1e-9
    return h
def analyze():
    h=hazard(.25);q3,q4=qmax(3),qmax(4)
    print('No-proposal coefficient',h,'Q ceilings',q3,q4)
    rows=[]; checks=[]
    for label in models:
        for g in ([.4] if label in ('narrow','wide') else [.2,.4,.6,1.,1.6]):
            a=readrun(label,g)
            base=readrun('baseline',g)
            assert len(a)==2000 and np.array_equal(a['id'],np.arange(100001,102001))
            assert max(a['err'])<.0001 and np.all(a['events']-2*a['reforms']==a['free'])
            zero=a['proposals']==0
            assert np.all(a['large'][zero]==9)
            p=passes(a,3);p4=passes(a,4)
            delta=p.astype(int)-passes(base,3).astype(int)
            four=a['four_time']>0
            rows.append(dict(rule=label,gamma=g,n=len(a),split3=p.sum(),split4=p4.sum(),all9=(a['large']==9).sum(),
                other=len(a)-p.sum()-p4.sum()-(a['large']==9).sum(),no_proposals=zero.sum(),no_proposal_bound=exp(-g*h),
                no_events=sum(a['events']==0),hit4=sum(four),hit4_before_any_double=sum(four&(a['four_Rmax']<2)),hit4_before_three_double=sum(four&(a['four_Rthird']<2)),
                three_free=sum(a['free']==3),three_free_lowQ=sum((a['free']==3)&(a['Q']<=q3)),
                match3=sum(p&(a['identity']==a['free_mask'])&(a['Q']<=q3)),match4=sum(p4&(a['identity']==a['free_mask'])&(a['Q']<=q4)),
                strict3=sum((a['large']==3)&(a['strict']==6)),loose3=sum((a['large']==3)&(a['loose']==6)),
                paired_change=delta.mean(),paired_se=delta.std(ddof=1)/sqrt(len(a)),max_error=max(a['err'])))
            if g==.4 and label not in ('narrow','wide'):
                b=readrun(label,g,'fine_')
                ref=a[:len(b)]
                checks.append(dict(rule=label,n=len(b),diff_3=sum(passes(b,3)!=passes(ref,3)),diff_4=sum(passes(b,4)!=passes(ref,4)),diff_9=sum((b['large']==9)!=(ref['large']==9)),diff_free_mask=sum(b['free_mask']!=ref['free_mask']),max_error=max(b['err'])))
    save('outcomes.csv',rows);save('step-check.csv',checks)
    for r in rows:print(r['rule'],r['gamma'],*[r[k] for k in ['split3','split4','all9','no_proposals','hit4','hit4_before_any_double','hit4_before_three_double','match3','match4']])
if __name__=='__main__':analyze()
