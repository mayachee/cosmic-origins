"""Other fluxes under the same law. Run in a separate process from baseline checks."""
import cap as base
import smooth as solver
import numpy as np
from scipy.optimize import brentq
def variant(ns,N,C):
    a=(np.asarray(ns)/3)**2
    signs=np.array([1]*N+[-1]*(4-N))
    K=brentq(lambda L:base.balance(L,a,signs)-base.lam,0,1/(8*a.max()),xtol=1e-17)
    k=np.sqrt(K)
    b0=-.5*np.log(base.roots(K,a,signs))
    if N:
        L=brentq(lambda v:base.balance(v,a[:N],signs[:N])-base.lam,0,.1/a[:N].max(),xtol=1e-17)
        x=base.roots(L,a[:N],signs[:N])
    else:
        L=base.lam/4;x=[]
    H=np.sqrt(L/(9-2*N));target=np.r_[x,np.zeros(4-N),np.zeros(N),np.full(5-N,H)]
    # Set both modules' globals as rhs is defined in cap, the BVP in smooth.
    for mod in (solver,base):
        mod.a=a;mod.K=K;mod.k=k;mod.b0=b0
    solver.sources=lambda u,c,p:source_original(u*kref/k,c,p)
    b,sol,info=solver.evolution(C,power=5,cut=1.e-6,tol=1.e-9)
    y=sol.y[:,-1];state=np.r_[np.exp(-2*y[:4]),y[5:]]
    mismatch=abs(state-target).max()
    print(ns,N,sol.t[-1],state.round(6),mismatch,flush=True)
    assert sol.t[-1]==420 and mismatch<1e-6
    return dict(flux=' '.join(map(str,ns)),root_signs=''.join('+' if s>0 else '-' for s in signs),C=C,K=K,d=9-2*N,external_rate=H,max_error=mismatch,cap_residual=info['cap_error'],time_residual=info['time_error'])
kref=base.k;source_original=solver.sources
if __name__=='__main__':
    rows=[]
    for ns,N in [([2,4,6,8],3),([2,4,5,5],2),([2,3,3,3],1),([2,2,2,2],0)]:
        rows.append(variant(ns,N,-.0001))
    base.save('alternatives.csv',rows)
