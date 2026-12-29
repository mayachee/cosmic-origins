"""Constrained toy interaction. Matrix elements and exactly grouped 9-cell dynamics."""
from math import comb,log2
from collections import defaultdict
from pathlib import Path
from itertools import product
import numpy as np
from scipy.linalg import eigh_tridiagonal
import csv
base=Path(__file__).resolve().parent
def save(name,rows):
    with open(base/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def entropy(p):
    return -sum(x*log2(x) for x in p if x>0)
def vote(p,n=9):
    return sum(comb(n,k)*p**k*(1-p)**(n-k) for k in range(n//2+1,n+1))
def local(t,c=1,det=0,scale=1.):
    # c is the mean of (-1)^(r+f+g) in the active triplet. det is the full diagonal splitting.
    rate=np.hypot(scale,det/2)
    return .5+c/8*(scale/rate)**2*np.sin(rate*np.asarray(t))**2
def coupling(j,level,kind='quadratic'):
    if kind=='shift':return 1.
    return np.sqrt((2*j+1.)*(2*j+2.))/np.sqrt((2*level+1.)*(2*level+2.))
def groups(n,sign):
    # State multiplicities at fixed number of convertible cells r,
    # initial total memory ones k, and initial number l of field excitations.
    # For positive sign all active cells start at 1,000. Negative gives 0,111.
    d={(0,0,0):1}
    trip=range(0,4,2) if sign==1 else range(1,4,2)
    for _ in range(n):
        nxt=defaultdict(int)
        for (r,k,l),w in d.items():
            for m,x,y in product((0,1),trip,[3-i for i in trip]):
                active=int((m,x) in [(1,0),(0,3)])
                nxt[r+active,k+m,l+x+y]+=w*comb(3,x)*comb(3,y)
        d=nxt
    assert sum(d.values())==32**n
    return d
def evolve(n,sign,level,times,kind='quadratic',det=0.):
    # All r convertible sites begin at the same pole, hence the symmetric ladder is exact.
    # h counts the number converted away from that pole.
    P=np.zeros((len(times),n+1));cache={};err=0.
    for (r,k,l),w in groups(n,sign).items():
        j=level+8*k+3*l
        if (r,j) not in cache:
            if r:
                off=np.array([np.sqrt((h+1)*(r-h))*coupling(j+h if sign==1 else j-h-1,level,kind) for h in range(r)])
                vals,U=eigh_tridiagonal(np.arange(r+1)*det*sign,off)
                amp=(np.exp(-1j*np.outer(times,vals))*U[0])@U.T
                prob=abs(amp)**2
            else:prob=np.ones((len(times),1))
            err=max(err,np.max(abs(prob.sum(axis=1)-1)))
            cache[r,j]=prob
        P[:,k-sign*np.arange(r+1)]+=w/32**n*cache[r,j]
    assert err<1e-11 and np.max(abs(P.sum(axis=1)-1))<1e-11
    return P
def stats(P):
    n=P.shape[1]-1
    pzero=1-P@np.arange(n+1)/n
    maj=P[:,:n//2+1].sum(axis=1)
    best=np.maximum(P[:,:n//2+1],P[:,::-1][:,:n//2+1]).sum(axis=1)
    # Entropy of measured strings under permutation invariance, not just entropy of count.
    H=-np.sum(P*np.log2(np.maximum(P,1.e-80)/np.array([comb(n,k) for k in range(n+1)])),axis=1)
    return np.array([pzero,maj,best,H]).T
def experiment():
    grid=np.linspace(-1.,1.,401)
    times=grid*np.pi
    rows=[];summ=[]
    for name,j,kind,det in [('shift',12000,'shift',0.),('weak_waves',12000,'quadratic',0.),('smaller',300,'quadratic',0.),('stress',10,'quadratic',0.),('detuned',12000,'quadratic',2.)]:
        for sign in (1,-1):
            P=evolve(9,sign,j,times,kind,det)
            r=stats(P)
            if kind=='shift':
                assert max(abs(r[:,0]-local(times,sign)))<1e-12
                assert max(abs(r[:,1]-vote(local(times,sign))))<1e-12
            assert np.max(abs(P-P[::-1]))<1e-12
            for x,p,y in zip(grid,P,r):
                rows.append(dict(model=name,J0=j,detuning=det,parity=sign,time_over_pi=x,zero=y[0],majority=y[1],best=y[2],string_entropy=y[3],**{f'P{k}':v for k,v in enumerate(p)}))
            i=200+np.argmax(r[200:,2]);z=r[300]
            summ.append(dict(model=name,parity=sign,J0=j,detuning=det,zero_half=z[0],majority_half=z[1],best_half=z[2],entropy_half=z[3],sampled_peak_time=grid[i],peak_best=r[i,2]))
    save('dynamics.csv',rows);save('summary.csv',summ)
if __name__=='__main__':experiment()
