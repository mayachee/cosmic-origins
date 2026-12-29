"""Exhaust positive compact flux tuples. Rational bounds certify existence decisions."""
from evolve import equilibrium,save,np,brentq
from fractions import Fraction as Q
from math import isqrt
from itertools import combinations
LAMBDA=Q(31,40)
def candidates(N,m):
    def visit(prefix,gap):
        remain=N-len(prefix)
        if not remain:
            yield prefix
            return
        bound=Q(m*m*(2*remain+4-N),8)/gap
        upper=isqrt((bound.numerator-1)//bound.denominator)
        for i in range(prefix[-1] if prefix else 1,upper+1):
            rest=gap-Q(m*m,4*i*i)
            if rest>0:yield from visit(prefix+(i,),rest)
    yield from visit((),LAMBDA)
def certify(ns,m):
    # Evaluate F at an interior test point near the maximum. Concavity
    # bounds the maximum above by its tangent, even if the peak estimate errs.
    a=[Q(i*i,m*m) for i in ns]
    width=1/(8*max(a))
    b=np.array([float(q) for q in a])
    t=brentq(lambda r:4-.5*np.sum(1+1/np.sqrt(1-b*r/max(b))),0,1-1e-12,xtol=1e-15)
    L=Q(t)*width
    scale=10**40
    lo=hi=4*L;dl=du=Q(4)
    for q in a:
        r=1-8*q*L
        v=isqrt(r.numerator*scale**2//r.denominator)
        s=Q(v,scale);u=Q(v+1,scale)
        assert 0<s and s*s<=r<u*u
        lo+=(1+s)**2/(16*q);hi+=(1+u)**2/(16*q)
        dl-=(1+1/s)/2;du-=(1+1/u)/2
    cap=hi+width*max(abs(dl),abs(du))
    assert sum(1/(4*q) for q in a)<LAMBDA
    if lo>LAMBDA:return True
    if cap<LAMBDA:return False
    raise RuntimeError('unresolved peak')
if __name__=='__main__':
    data=[];counts=[]
    for m in (1,2,3,4,5,10,20):
        summary=dict(m=m,unit_parameter=float(LAMBDA/m**2))
        for N in [1,2,3]:
            n=0
            for ns in candidates(N,m):
                good=certify(ns,m)
                res=equilibrium(ns,m)
                assert (res is not None)==good
                if good:
                    u,h,w=res;n+=1
                    data.append(dict(m=m,d=9-2*N,compact_flux=' '.join(map(str,ns)),radii=' '.join('%.10g'%r for r in u**-.5),H=h,smallest_mode=w.min()))
            summary['d'+str(9-2*N)]=n
        print(summary);counts.append(summary)
    save('sector-counts.csv',counts);save('sectors.csv',data)
