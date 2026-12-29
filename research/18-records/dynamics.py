"""Separate tests for stability under preparation H and a closed readout interaction."""
from records import *
from math import log10, sqrt, ceil, floor
def persistence(N):
    # e0 <= -.625 N for J=1,h=.5 via a product trial state.
    # On |m|<=.4 the positive ground amplitudes obey a_k<=r max(a_(k-1),a_(k+1)).
    L=(N-1)//2
    k0=(3*N+9)//10
    d=L-k0+1
    r=.5*(N+1)/(.545*N)
    amp=d*log10(r)
    # norm of (H-E)|+> is twice the central link times the full center amplitude
    speed=log10(2)+log10((N+1)/4)+amp
    return dict(N=N,steps=d,ratio=r,log10_amp_bound=amp,log10_speed_bound=speed)
def pointer():
    N=65535
    r=local()
    a=np.diag(np.sqrt(np.arange(1,67)),1)
    Q=a+a.T;P=1j*(a.T-a)
    D=(Q@P+P@Q)/2
    rho=np.zeros_like(P);rho[:65:2,:65:2]=r
    d=np.trace(rho@D).real
    v=np.trace(rho@D@D).real-d*d
    assert abs(d-2*state(32,1/3)[1]['c'])<1e-11
    rows=[]
    for J,h in [(1,.5),(0,1)]:
        x,p,_=ground(N,h,J)
        b=x@p;w=p@((x-b)**2)
        for tau in [0,.01,.025,.05,.10,.25,.5,1,2,4,8,16]:
            mu=tau*d*b
            V=.01**2+tau*tau*(v/N+d*d*w)
            eps=min(.5,V/(V+mu**2))
            rows.append(dict(N=N,J=J,h=h,tau=tau,local_mean=d,local_variance=v,plus_mean=mu,minus_mean=-mu,sd=sqrt(V),error_upper=eps,coherence_upper=2*sqrt(eps*(1-eps))))
    return rows
def gap():
    # solve the two parity blocks at modest N. No extrapolation of small gaps.
    rows=[]
    for n in [3,5,7,9,11,15,19,23,27,31,35,39,43,47]:
        k=np.arange((n+1)//2)
        d=-(n-2*k)**2/(2*n)
        off=-.5*np.sqrt((n-k)*(k+1))
        def energy(s):
            z=d.copy();z[-1]+=s*off[-1]
            return eigh_tridiagonal(z,off[:-1],eigvals_only=True,select='i',select_range=(0,0))[0]
        split=energy(-1)-energy(1)
        assert split>0
        rows.append(dict(N=n,gap=split))
    return rows
if __name__=='__main__':
    a=persistence(65535);print(a)
    P=pointer();print(P[7],P[11])
    G=gap();print(G[0],G[-1])
    save('pointer.csv',P);save('persistence.csv',[a]);save('gap.csv',G)
