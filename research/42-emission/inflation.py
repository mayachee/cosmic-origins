"""Step 40. Linear quantum modes and a separate homogeneous classical test."""
from pathlib import Path
from math import pi,exp,log,sqrt,acos
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import spherical_jn
from scipy.integrate import trapezoid
root=Path(__file__).resolve().parent
sep=2.2921563941472556
H=.49515792979387957
lam=.01
def simulate(mu=8.,r=1.10,b=.25,l=lam,kmin=1.,kmax=250.,n=601,state='instant',tol=1.e-8,method='DOP853',fraction=1.,spectrum=False):
    nc=log(r)/b
    def depth(t):return mu**2*(1-r**2*exp(-2*b*t))
    k=np.geomspace(kmin,kmax,n)
    w=np.sqrt(k**2-depth(0))
    # complex mode functions u=sqrt(2k^3) S_k/H up to a constant phase
    if state=='instant':
        u=k*np.sqrt(k/w)+0j
        p=(-1-1j*w)*u
    elif state=='massless':
        u=1-1j*k
        p=-k**2+0j
    else:raise ValueError(state)
    assert np.max(abs(np.imag(u*np.conj(p))/k**3-1))<1.e-12
    def rhs(t,y):
        q=y[:n];v=y[n:]
        return np.r_[v,-3*v-(k**2*exp(-2*t)-depth(t))*q]
    def stats(t,y):
        cutoff=exp(t)*sqrt(max(0.,depth(t)))
        if cutoff<=kmin:return np.array([0.,0.,0.,0.])
        assert cutoff<=kmax*1.000001
        j=np.searchsorted(k,cutoff)
        x=np.r_[k[:j],cutoff]
        power=np.abs(y[:n])**2
        z=np.r_[power[:j],np.interp(cutoff,k,power)]/(4*pi**2)
        a=trapezoid(z,np.log(x))
        rho=trapezoid(z*np.sinc(x*2*exp(-sep)/pi),np.log(x))/a
        return np.array([3*l*a/depth(t),rho,1-acos(np.clip(rho,-1,1))/pi,a])
    def stop(t,y):return stats(t,y)[0]-fraction
    stop.terminal=True
    stop.direction=1
    end=brentq(lambda t:exp(t)*sqrt(max(0,depth(t)))-kmax,nc,15)
    sol=solve_ivp(rhs,[0,end],np.r_[u,p],rtol=tol,atol=tol*1.e-3,method=method,events=stop)
    if sol.status!=1:raise RuntimeError(f'No crossing before Kmax, final t {end} and ratio {stats(end,sol.y[:,-1])[0]}')
    t=sol.t[-1]
    ratio,rho,agree,a=stats(t,sol.y[:,-1])
    if spectrum:
        return t,k,sol.y[:n,-1],sol.y[n:,-1],depth(t)
    return np.array([mu,r,b,l,nc,t,t-sep,rho,agree,sqrt(a),sqrt(2*depth(t)),exp(t)*sqrt(depth(t))])
if __name__=='__main__':
    for m in [3,4,6,8,10,12,16,24,32]:
        try:print(simulate(m))
        except RuntimeError as e:print(e)
