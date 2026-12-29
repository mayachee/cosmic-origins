"""Exact rational certificate for all nonnegative interaction strengths."""
from fractions import Fraction as F
from math import comb, expm1, exp
from pathlib import Path
import csv
OUT=Path(__file__).resolve().parent
def coefficients():
    # Conditional on i successes in 18 Bernoulli trials, count configurations
    # touching no more than 3 of 9 disjoint pairs, with at least 3 successes.
    out=[]
    for i in range(19):
        good=sum(comb(9,k)*comb(k,i-k)*2**(2*k-i) for k in range(1,4)
                 if k<=i<=2*k and i>=3)
        out.append(F(good,comb(18,i)))
    return out

def split(c):
    l,r=[],[]
    while c:
        l.append(c[0]); r.append(c[-1])
        c=[(a+b)/2 for a,b in zip(c,c[1:])]
    return [l,r[::-1]]

def certificate():
    c=coefficients()
    assert c[3:7]==[1,F(29,85),F(1,17),F(1,221)]
    intervals=[c]
    for _ in range(4):
        intervals=[part for vec in intervals for part in split(vec)]
    cap=max(map(max,intervals))
    assert cap<F(319,1000)
    return cap,intervals

def prob(n,p,k):
    return comb(n,k)*p**k*(1-p)**(n-k)
def interval(a):
    p=-expm1(-a/3)
    q=-expm1(-2*a/3)
    top=sum(prob(18,p,i)*float(c) for i,c in enumerate(coefficients()))
    # For the optional lower envelope, P(N>=3)>=slow, P(N>=4)<=fast.
    bottom=max(0.,sum(prob(9,q,i) for i in range(3,10))-sum(prob(18,p,i) for i in range(4,19)))
    return bottom,top

if __name__=="__main__":
    cap,intervals=certificate()
    print('Exact upper certificate:',cap, float(cap))
    with (OUT/'certificate.csv').open('w',newline='') as h:
        w=csv.writer(h)
        w.writerow(['p_start','p_end','exact_bound','decimal'])
        for i,c in enumerate(intervals):
            w.writerow([F(i,16),F(i+1,16),max(c),float(max(c))])
    for a in (.05,.1,.2,.3,.6,1,1.5,2):
        print(a,interval(a),'P(zero)',exp(-6*a))
