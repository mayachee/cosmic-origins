"""Exact coefficients for a free tensor sector on a closed radiation background."""
from pathlib import Path
from math import log
import numpy as np
base=Path(__file__).resolve().parent
def multiplicity(n):return 2*(n*n-4) if n>=3 else 0
def coeffs(L,nmax=None):
    c=[0]*(L+1)
    for n in range(3,min(L,nmax or L)+1):
        a=n*multiplicity(n)
        for k in range(n,L+1,n): c[k]+=a
    D=[1]
    for t in range(1,L+1):
        v=sum(x*y for x,y in zip(D,c[t:0:-1]))
        q,r=divmod(v,t)
        assert r==0
        D.append(q)
    return D
if __name__=='__main__':
    D=coeffs(8448)
    print('Digits in final count',len(str(D[-1])))
    np.save(base/'logcounts.npy',[log(v) if v else -np.inf for v in D])
