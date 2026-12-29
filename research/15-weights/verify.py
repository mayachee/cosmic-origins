from rank import *
import mpmath as mp
from collections import Counter
mp.mp.dps=55
def mpf(q):
    q=F(q)
    return mp.mpf(q.numerator)/q.denominator
def check(r):
    a=[(mp.mpf(n)/3)**2 for n in r['flux'].split()]
    lam=mp.mpf(31)/40
    def x(k):
        return [k if c==0 else (1+(1 if s=='+' else -1)*mp.sqrt(1-8*c*k))/(4*c) for s,c in zip(r['branch'],a)]
    def eq(k):return 4*k+sum(c*v*v for v,c in zip(x(k),a))-lam
    if max(a)>0:
        lo,hi=mpf(r['lo'])/(8*max(a)),mpf(r['hi'])/(8*max(a))
        assert eq(lo)*eq(hi)<0
        for _ in range(145):
            mid=(lo+hi)/2
            if eq(lo)*eq(mid)>0:lo=mid
            else:hi=mid
        k=(lo+hi)/2
    else:k=lam/4
    y=x(k)
    assert abs(eq(k))<mp.mpf('1e-39')
    # Direct full Euclidean action stripped of the common (4 pi)^5 factor.
    v=(k+sum(y)-lam-sum(c*u*u for u,c in zip(y,a)))/(k*mp.fprod(y))
    assert abs(v*mp.fprod(y)-1)<mp.mpf('1e-36')
    return v
if __name__=='__main__':
    rows=catalogue()
    vs=[check(r) for r in rows]
    print('counts by zero-flux number',Counter(r['flux'].split().count('0') for r in rows))
    print('relative discrepancy',max(abs(v/float(r['volume'])-1) for v,r in zip(vs,rows)))
    print('minimum separation',min(u-v for u,v in zip(vs,vs[1:])))
    assert all(u>v for u,v in zip(vs,vs[1:]))
