"""Step 38. A coarse stochastic tree, without choosing a preferred sign."""
from pathlib import Path
from math import log,sqrt,pi,exp
import csv
import numpy as np
from scipy.special import ndtr
from scipy.optimize import brentq

base=Path(__file__).resolve().parent
# Fitted geometry, hot response and vacuum threshold from step 37.
H=0.49515792979387957
N=46.55831900718434
Nexit=44.26616261303708
shared=N-Nexit
tc=1315616.424059245
mem={1:.8552255435801119,10:.34976341094889435,100:.00016422634345978357}
sig=.05  # illustration only. Units of the cold field magnitude
def tree(b=8,levels=6,flip=0.,dx=.01,L=22.,n0=shared):
    """Return all-matter probabilities at each generation in the chosen model."""
    assert 0<=flip<=.5 and n0>0 and levels>=1
    step=log(b)/3
    x=dx*np.arange(-round(L/dx),round(L/dx)+1)
    weight=np.exp(-x*x/(2*n0))
    weight/=weight.sum()
    # For the symmetric initial law the single cell has either sign with prob 1/2.
    # First split is analytic conditional on common field x, including sign flips.
    q=(flip+(1-2*flip)*ndtr(x/sqrt(step)))**b
    ans=[.5,float(weight@q)]
    pad=int(np.ceil(11*sqrt(step)/dx))
    w=dx*np.arange(-pad,pad+1)
    kernel=np.exp(-w*w/(2*step))
    kernel/=kernel.sum()
    for j in range(2,levels+1):
        q=np.convolve(np.pad(q,pad,mode='edge'),kernel,mode='valid')**b
        ans.append(float(weight@q))
    return np.array(ans)
def run():
    print('Shared e-folds',shared,'common RMS in GeV',H/(2*pi)*sqrt(shared))
    print('d, cells, uniform either, matter, mixed, uniform either binary')
    octree=tree()
    binary=tree(2,18)[::3]
    for d,(p,q) in enumerate(zip(octree,binary)):
        print(d,8**d,2*p,p,1-2*p,2*q)
    print('One doubling, independent regions conditional only on shared Gaussian field')
    def integrand(n0):return 2*tree(8,1,n0=n0)[1]-.5
    print('Shared duration for 50% uniformity at first split',brentq(integrand,.02,8))
    fields=['branching','radius_doublings','cells','independent_flip_probability','uniform_matter','uniform_antimatter','mixed']
    with (base/'probabilities.csv').open('w',newline='') as f:
        w=csv.writer(f,lineterminator='\n')
        w.writerow(fields)
        for b in [8,2]:
            stride=1 if b==8 else 3
            for flip in [0.,.001,.01,.05,.1,.25,.5]:
                probs=tree(b,6*stride,flip)[::stride]
                for d,p in enumerate(probs):
                    w.writerow([b,d,b**(d*stride),flip,p,p,1-2*p])
    print('Example independent Gaussian kick after the hot interval. RMS',sig)
    for k,m in mem.items():
        f=ndtr(-m/sig)
        print('k, remaining, flip, uniform either for 8 and 64',k,m,f,2*tree(flip=f)[1:3])
    print('At 512 independent signs log10 P(uniform either) =',-511*log(2,10))
if __name__=='__main__':run()
