from scan import branches,isolate,F
import numpy as np
from scipy.linalg import helmert
from scipy.optimize import brentq
import csv
from pathlib import Path
base=Path(__file__).parent
B=helmert(4).T
def save(name,rows):
    with open(base/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0])
        w.writeheader();w.writerows(rows)
def catalogue(lam=F(31,40)):
    L=float(lam)
    rows=[]
    for m in range(1,5):
      for row in branches(gap=lam,size=m):
        n,s=np.array(row).T
        a=(n/3)**2
        for l,h in isolate(row,lam):
            def roots(t):
                y=np.sqrt(np.maximum(1-(n/n[-1])**2*t,0))
                return np.where(s>0,(1+y)/(4*a),t/(4*a[-1])/(1+y))
            def fun(t):return t/(2*a[-1])+a@(roots(t)**2)-L
            t=brentq(fun,float(l),float(h),xtol=1e-16,rtol=1e-15)
            K=t/(8*a[-1]);x=np.r_[np.full(4-m,K),roots(t)]
            assert 0<t<1 and abs(fun(t))<1e-14
            e=np.linalg.eigvalsh(B.T@np.diag(4-2*x/K)@B)
            assert np.min(abs(e))>1e-7
            rows.append(dict(flux=' '.join(map(str,[0]*(4-m)+list(n))),branch='0'*(4-m)+''.join('+' if v>0 else '-' for v in s),
                K=K,volume=1/np.prod(x),growing_shape_modes=sum(e>0),**{'x'+str(j+1):u for j,u in enumerate(x)},
                lo=str(l),hi=str(h),beta_max=e[-1]))
    K=L/4
    rows.append(dict(flux='0 0 0 0',branch='0000',K=K,volume=K**-4,growing_shape_modes=3,**{'x'+str(j+1):K for j in range(4)},lo='',hi='',beta_max=2.))
    return sorted(rows,key=lambda r:-r['volume'])
if __name__=='__main__':
    rows=catalogue(); save('catalogue.csv',rows)
    for i,r in enumerate(rows):
        print(i+1,r['flux'],r['branch'],'%.8f'%r['K'],'%.5f'%r['volume'],r['growing_shape_modes'])
