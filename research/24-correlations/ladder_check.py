"""Exact one-cell doublet sum with the q^2 matrix element, including three reference modes."""
from model import *
from collections import defaultdict
from bath import bosons
def distribution(kind,sign,N):
    d=defaultdict(float)
    for x in product(range(2 if kind=='binary' else N+1),repeat=3):
        s=sum(x)
        prob=(1+sign*(-1)**sum(i>0 for i in x))*(.125 if kind=='binary' else 2.**(-s-3))
        if prob:d[tuple(sorted(x))]+=prob
    return d
def single(kind,sign,J,N=36,mode='quadratic'):
    P=distribution(kind,sign,N);R=distribution(kind,-sign,N)
    a=np.array(list(P));p=np.array(list(P.values()))
    r=np.bincount([sum(k) for k in R],weights=list(R.values()))
    assert 1-p.sum()*r.sum()<7*2.**(-N)
    m=a.sum(axis=1)
    down=np.sqrt((a+1).prod(axis=1));up=np.sqrt(a.prod(axis=1))
    zero=.5
    for l,w in enumerate(r):
        initial=J+3*(m+l)
        x=down*coupling(initial+8,J,mode)
        y=up*coupling(initial-1,J,mode)
        zero+=.5*w*(p@(np.sin(x*np.pi/2)**2-np.sin(y*np.pi/2)**2))
    return zero
if __name__=='__main__':
    out=[]
    for kind in ['binary','geometric']:
        for sign in (1,0,-1):
            ref=bosons([np.pi/2],kind,sign)[0][0]
            assert abs(single(kind,sign,12000,mode='shift')-ref)<1e-9
            for J in (300,12000):
                x=single(kind,sign,J)
                assert abs(x-single(kind,sign,J,42))<1e-9
                out.append(dict(initial=kind,parity=sign,J0=J,shift_zero=ref,quadratic_zero=x))
    save('one-cell.csv',out)
