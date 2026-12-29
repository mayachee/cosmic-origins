"""Finite, constrained register. Exact counts, then floating point probabilities."""
from math import comb,log2,fsum
from pathlib import Path
import csv
import numpy as np
from scipy.special import softmax,logsumexp,xlogy
from scipy.optimize import brentq
base=Path(__file__).resolve().parent
def save(name,rows):
    with open(base/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
def counts(d=8,n=9,m=96):
    # rows are compensator levels, columns count memory ones
    return np.array([[comb(n,k)*comb(m,j-d*k) if 0<=j-d*k<=m else 0
        for k in range(n+1)] for j in range(m+n*d+1)],dtype=object)
def binary_cost(p,q):
    return (xlogy(p,p/q)+xlogy(1-p,(1-p)/(1-q)))/np.log(2)
def metrics(w):
    w=list(w);D=sum(w);p=np.array([float(x/D) for x in w])
    return dict(blank=p[0],ready=sum(w[:len(w)//2])/D,memory_entropy=-sum(x*log2(x/comb(len(w)-1,k)) for k,x in enumerate(p) if x))
def scan(d):
    a=counts(d);total=sum(a.flat)
    assert total==2**105
    out=[]
    for j,w in enumerate(a.cumsum(axis=0)):
        rank=sum(w)
        out.append(dict(gap=d,limit=j,states=rank,**metrics(w),deficit=log2(total/rank),fraction=rank/total))
    return out
def optimize(d,task,target):
    a=counts(d)
    # Uniform within each geometry level. a_j = fraction that satisfies the test.
    D=a.sum(axis=1);ok=D>0;D=D[ok];a=a[ok]
    frac=(a[:,0] if task=='blank' else a[:,:5].sum(axis=1))/D
    frac=frac.astype(float)
    logq=np.log(D.astype(float)/2**105)
    def mean(b):return softmax(logq+b*frac)@frac
    if target>=max(frac):raise ValueError('outside finite-tilt range')
    b=brentq(lambda b:mean(b)-target,0,1e4,xtol=1e-13)
    p=softmax(logq+b*frac)
    cost=(b*target-logsumexp(logq+b*frac))/np.log(2)
    q=1/512 if task=='blank' else .5
    assert abs(mean(b)-target)<1e-11
    assert abs(np.sum(xlogy(p,p/np.exp(logq)))/np.log(2)-cost)<1e-8
    assert cost>=binary_cost(target,q)-1e-10
    return dict(gap=d,test=task,target=target,tilt=b,minimum_bits=cost,
            unrestricted_bound_bits=binary_cost(target,q)),[dict(gap=d,test=task,target=target,j=int(j),uniform=np.exp(l),conditional=f,optimal=w)
                 for j,l,f,w in zip(np.where(ok)[0],logq,frac,p)]
def transition(n,theta):
    # A high label rotates all memory bits through theta. Track output Hamming weight.
    p=np.sin(theta)**2
    A=np.zeros((n+1,n+1))
    for k in range(n+1):
        for lost in range(k+1):
            for gained in range(n-k+1):
                A[k,k-lost+gained]+=comb(k,lost)*comb(n-k,gained)*p**(lost+gained)*(1-p)**(n-lost-gained)
    assert np.allclose(A.sum(axis=1),1.)
    return A
def main():
    rows=sum((scan(d) for d in [0,1,2,4,8,12]),[]);save('limits.csv',rows)
    opts=[];profiles=[]
    for d in (1,2,4,8,12):
        for t in ('blank','majority'):
            for target in (.90,.99,.999):
                r,profile=optimize(d,t,target);opts.append(r);profiles.extend(profile)
    save('optima.csv',opts);save('weights.csv',profiles)
    evolution=[]
    for d,J in [(0,32),(8,32),(8,60),(8,76),(8,80),(8,96),(8,168)]:
        w=counts(d)[:J+1].sum(axis=0);p=(w/sum(w)).astype(float)
        for j in range(-100,101):
            A=transition(9,j*np.pi/200)
            high=p@A
            accuracy=.5*(sum(p[:5])+sum(high[5:]))
            evolution.append(dict(gap=d,limit=J,theta_over_half_pi=j/100,majority_accuracy=accuracy,
                    best_weight_accuracy=.5+.25*sum(abs(p-high)),high_mean_ones=high@np.arange(10)))
    save('writing.csv',evolution)
    print('exact cutoff cases',len(rows),'tilted optima',len(opts),'write samples',len(evolution))
    print(*[r for r in opts if r['gap']==8 and r['target']==.99],sep='\n')
if __name__=='__main__':main()
