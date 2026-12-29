from fractions import Fraction as F
from math import isqrt
from collections import Counter
def branches(prefix=(),gap=F(31,40),size=4):
    r=len(prefix)
    assert gap, prefix
    if r==size:
        yield prefix
        return
    limit=F(9,4)*(size+3-r if gap>0 else 1)/abs(gap)
    m=isqrt(int(limit))
    for n in range(prefix[-1][0] if prefix else 1,m+1):
        for s in (-1,1):
            if prefix and (n,s)<prefix[-1]:continue
            yield from branches(prefix+((n,s),),gap-(F(9,4*n*n) if s==1 else 0),size)
if __name__=='__main__':
 b=list(branches())
 print(len(b),len(set(tuple(n for n,s in row) for row in b)),max(row[-1][0] for row in b),b[-3:])
 print(Counter(row[-1][0] for row in b).most_common(10))
def group(row):
    c=Counter()
    for n,s in row:c[n]+=s
    return [(F(9,4*n*n),F(n*n,row[-1][0]**2),c[n]) for n in c if c[n]]
def bounds(v):
    z=isqrt((v.numerator<<160)//v.denominator)
    return F(z,2**80),F(z+1,2**80)
def isolate(row,lam=F(31,40)):
    terms=group(row); q=F(9,4*row[-1][0]**2)
    c=sum(F(9,8*n*n) for n,s in row)-lam
    # F(t) - lambda = c + (2-m/4)*q*t + .5 sum q_i sigma_i sqrt(1 - b_i t)
    def intvl(l,h):
        factor=F(8-len(row),4)
        lo,hi=c+factor*q*l,c+factor*q*h
        d,e=4*factor,4*factor # 4/q times derivative
        for u,b,s in terms:
            r=bounds(1-b*h)[0];R=bounds(1-b*l)[1]
            lo+=u*s*(r if s>0 else R)/2
            hi+=u*s*(R if s>0 else r)/2
            d-=s/(r if s>0 else R) if r or s<0 else float("inf")
            e-=s/(R if s>0 else r) if r or s>0 else -float("inf")
        return lo,hi,d,e
    def sign(x):
        lo,hi,_,_=intvl(x,x)
        assert lo>0 or hi<0,(row,x,lo,hi)
        return 1 if lo>0 else -1
    todo=[(F(0),F(1),0)]
    while todo:
        l,h,dep=todo.pop()
        assert dep<55,(row,l,h)
        lo,hi,d,e=intvl(l,h)
        if lo>0 or hi<0:continue
        if d>0 or e<0:
            if sign(l)!=sign(h):yield (l,h)
        else:
            m=(l+h)/2
            todo.extend([(l,m,dep+1),(m,h,dep+1)])
if __name__=='__main__':
 roots=[(row,lh) for row in b for lh in isolate(row)]
 print(len(roots),max(x[-1][0] for x,lh in roots))
