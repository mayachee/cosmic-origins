"""Two counterfactual directions of reading in a reversible finite register."""
from math import comb,log2
import csv
def entropy(p):
    return -sum(x*log2(x) for x in (1-p,p) if x)
def read(t,p,k=32):
    # L=2k, so in [-k,k] all comparisons involve distinct signal and memory slots
    assert abs(t)<=k
    return .5+(p-.5)*max(0,t)/k,.5+(p-.5)*max(0,-t)/k
def hit(k,p,m):
    return sum(comb(k,j)*p**j*(1-p)**(k-j) for j in range(m,k+1))
def flip(s):
    a,x,y,v,w=s
    return a,x,y,-v,-w
def rotate(a,v):
    return a[-v:]+a[:-v]
def step(s):
    # All configurations use the same XOR across the seam between last and first.
    a,x,y,v,w=s
    x=list(x)
    x[-1 if w==1 else 0]^=a[-1 if v==1 else 0]
    return rotate(a,v),rotate(tuple(x),w),rotate(y,w),v,w
def undo(s):
    return flip(step(flip(s)))
def observe(s,k):
    # Inspect present pairs indexed by their nearby seam crossings.
    a,x,y,v,w=s
    out=[]
    for interval in (range(-k,0),range(k)):
        n=0
        for j in interval:
            i=((-1 if v==1 else 0)-j*v)%len(a)
            b=((-1 if w==1 else 0)-j*w)%len(x)
            n+=(x[b]^y[b])==a[i]
        out.append(n)
    return tuple(out)
if __name__=='__main__':
    with open('windows.csv','w',newline='') as f:
        out=csv.writer(f)
        out.writerow(['K','pair_agreement','time','earlier_accuracy','later_accuracy','pair_order_used_bits','initial_total_deficit_bits'])
        for k in [8,16,32,64,128]:
            for i in range(50,101):
                p=i/100
                for t in range(-k,k+1):
                    out.writerow([k,p,t,*read(t,p,k),abs(t)*(1-entropy(p)),2*k*(1-entropy(p))])
    k=32
    m=29
    for p in [.5,.75,.9,.95,1]:
        print('p, initial order per pair, order used after 32 steps, P(>=29 hits)',p,1-entropy(p),k*(1-entropy(p)),hit(k,p,m))
    q=hit(k,.5,m)
    print('equilibrium one specified direction',q,'reciprocal',1/q)
    print('equilibrium earlier only, later only, both',q*(1-q),q*(1-q),q*q)
    print('P(>=61 of 64 pairs match at one equilibrium snapshot)',hit(64,.5,61))
