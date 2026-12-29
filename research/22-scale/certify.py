"""Exact integer bounds on conditionals for 0 < q <= 1, no position grid."""
from math import factorial as fac,comb as choose,lcm
from functools import lru_cache
comb=lru_cache(None)(choose)
from fractions import Fraction
import json
from pathlib import Path
def coefficients(b,m=96,d=8,integral=False):
    # H_n(q)^2 / (2^n n!) with e^-q^2 and common prefactors removed.
    # Divide by y^b, y=q^2. Scale all by 2^nmax nmax!.
    N=2*(m+9*d);top=N+b
    scale=(1<<top)*fac(top)
    W=[[0]*(N+1) for _ in range(10)]
    for j in range(N//2+1):
        n=2*j+b
        h=[(-1)**(j-r)*2**(2*r+b)*fac(n)//(fac(j-r)*fac(2*r+b)) for r in range(j+1)]
        s=[0]*(2*j+1)
        for i,u in enumerate(h):
            for v,z in enumerate(h):s[i+v]+=u*z
        a=scale//((1<<n)*fac(n))
        for k in range(10):
            l=j-d*k
            if 0<=l<=m:
                c=comb(9,k)*comb(m,l)*a
                for t,v in enumerate(s):W[k][t]+=c*v
    if integral:
        # Integrate q^(2b) W(q^2) over [0,Q] and divide by Q^(2b+1).
        # Exclude Gaussian. Restore later by a decreasing-weight argument.
        den=[2*(i+b)+1 for i in range(N+1)]
        common=lcm(*den)
        W=[[x*(common//z) for x,z in zip(w,den)] for w in W]
    # At y=t/(1+t), (1+t)^N W(t/(1+t)) has integral coefficients.
    return [[sum(w[i]*comb(N-i,r-i) for i in range(r+1)) for r in range(N+1)] for w in W]
def bisect(w):
    # Homogeneous Bernstein form sum w_i y^i (1-y)^(N-i).
    # Split at 1/2. Factor of 2^N common.
    N=len(w)-1
    def left(z):
        return [sum(z[i]*comb(N-i,r-i) for i in range(r+1))<<(N-r) for r in range(N+1)]
    return left(w),left(w[::-1])[::-1]
def certify(b,limit=9100,blank=260,integral=False):
    todo=[(0,0,coefficients(b,integral=integral))];done=[]
    while todo:
        l,h,W=todo.pop()
        assert h<=25
        acc=Fraction(0);p0=Fraction(0)
        for w in zip(*W):
            D=sum(w)
            if D<=0:break
            a=sum(max(w[k],w[9-k]) for k in range(5))
            if a*10000>=limit*D or w[0]*10000>=blank*D:break
            acc=max(acc,Fraction(a,D));p0=max(p0,Fraction(w[0],D))
        else:
            done.append([l,h,float(acc),float(p0)])
            continue
        halves=list(zip(*(bisect(w) for w in W)))
        for i,R in enumerate(halves):todo.append((l*2+i,h+1,R))
    assert sum(Fraction(1,2**h) for l,h,_,_ in done)==1
    return sorted(done,key=lambda r:r[0]/2**r[1])
if __name__=='__main__':
    out={}
    for b in [0,1]:
        for mode in ['points','windows']:
            L=certify(b) if mode=='points' else certify(b,5600,34,True)
            out[mode+str(b)]=L
            print(mode,b,len(L),max(a for _,_,a,_ in L),max(p for _,_,_,p in L),flush=True)
    Path(__file__).with_name('certificate.json').write_text(json.dumps(out,indent=1))
