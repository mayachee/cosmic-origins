"""Geometric contact test for two moving straight segments. Length scale L=1."""
from math import pi,gamma,prod,log1p,expm1,exp,sqrt
from itertools import product
from pathlib import Path
import csv
import numpy as np

OUT=Path(__file__).resolve().parent
def unit_ball(d):
    return pi**(d/2)/gamma(1+d/2)
def mean_volume(d,j):
    # Mean j-volume spanned by j independent uniform directions in R^d.
    return prod(gamma((d-k+1)/2)*gamma(d/2)/(gamma((d-k)/2)*gamma((d+1)/2))
                for k in range(1,j))
def coefficients(d,parallel=False,radius=2.):
    # Coefficient of width^(d-j), for 0 <= j <= min(d,3).
    weights=[1,3,2,0] if parallel else [1,3,3,1]
    return [weights[j]*unit_ball(d-j)*mean_volume(d,j)/(unit_ball(d)*radius**d)
            for j in range(min(d,3)+1)]
def contact(d,width,parallel=False,radius=2.):
    assert d>=1 and 0<=width<=radius-1.5
    return sum(c*width**(d-j) for j,c in enumerate(coefficients(d,parallel,radius)))
def stopping(width,tries,parallel=False,radius=2.):
    # An illustrative rule, not string dynamics. Bin 9 includes passage of every stage.
    rem=1.
    probs=[]
    for d in range(1,10):
        log_fail=tries*log1p(-contact(d,width,parallel,radius))
        probs.append(rem*exp(log_fail))
        rem*=-expm1(log_fail)
    probs.append(rem)
    assert abs(sum(probs)-1)<1e-12
    return probs

def write(name,rows):
    with (OUT/name).open('w',newline='') as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)
def simulate(d,n,parallel,seed):
    # Independent geometry check. Project a random offset onto a box image
    # by solving least squares on every possible face, edge and vertex.
    rng=np.random.default_rng(seed)
    m=2 if parallel else 3
    batches=[]
    for start in range(0,n,5000):
        b=min(5000,n-start)
        mat=rng.normal(size=(b,d,m))
        mat/=np.linalg.norm(mat,axis=1,keepdims=True)
        if parallel: mat[:,:,0]*=2
        initial=rng.normal(size=(b,d))
        initial*=2*rng.random((b,1))**(1/d)/np.linalg.norm(initial,axis=1,keepdims=True)
        best=np.full(b,np.inf)
        inverses={}
        for state in product([-1,0,1],repeat=m):
            free=tuple(i for i,x in enumerate(state) if x==0)
            residual=initial-mat@(np.asarray(state)/2)
            if free:
                A=mat[:,:,free]
                if free not in inverses:
                    inverses[free]=np.linalg.pinv(A)
                fitted=(inverses[free]@residual[:,:,None])[:,:,0]
                valid=(np.abs(fitted)<=.5+1e-12).all(axis=1)
                residual-=(A@fitted[:,:,None])[:,:,0]
            else: valid=np.ones(b,dtype=bool)
            best=np.minimum(best,np.where(valid,np.linalg.norm(residual,axis=1),np.inf))
        batches.append(best)
    return np.concatenate(batches)

def main():
    assert abs(contact(3,0)-3/256)<1e-14
    assert all(contact(d,0)==0 for d in range(4,10))
    assert contact(3,0,True)==0
    scenarios=[];data=[];checks=[]
    for w in [0,.001,.01,.05,.1,.2]:
        for parallel in (False,True):
            ps=[contact(d,w,parallel) for d in range(1,10)]
            assert all(0<=p<=1 for p in ps)
            for d,p in enumerate(ps,1):
                data.append(dict(d=d,range_over_length=w,parallel=parallel,p_contact=p))
            for radius in [2.,3.]:
                for tries in [10,30,100,300,1000,3000,30000]:
                    q=stopping(w,tries,parallel,radius)
                    scenarios.append(dict(range_over_length=w,parallel=parallel,offset_radius=radius,tries=tries,
                         mode=q.index(max(q)),**{'P_'+str(i):v for i,v in enumerate(q)}))
                    if w==.01 and tries in [10,300,30000]:
                        print('w, parallel, R, attempts, mode, P3:',w,parallel,radius,tries,q.index(max(q)),q[3])
    write('contact.csv',data)
    write('stopping.csv',scenarios)
    n=120000
    for d,par in [(3,False),(4,False),(3,True)]:
        seed=5300+d+int(par)*12
        dist=simulate(d,n,par,seed)
        for w in [0.,.01,.05,.1]:
            p=contact(d,w,par)
            hits=int(np.count_nonzero(dist<=w+1e-10))
            expected=n*p
            z=(hits-expected)/sqrt(n*p*(1-p)) if p else 0.
            assert (p or hits==0) and abs(z)<5
            print('dimension, parallel, range, expected, simulated, deviation in std:',d,par,w,round(expected,2),hits,round(z,2))
            checks.append(dict(d=d,parallel=par,range_over_length=w,n=n,seed=seed,expected_hits=expected,hits=hits,
                               standardized_residual=z if p else ''))
    write('checks.csv',checks)
if __name__=='__main__':
    main()
