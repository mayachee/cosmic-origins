"""Prepare the homogeneous mean AND Gaussian modes before the instability."""
from protection import *
from domains import nu,grow,out,R as radius,sites
import numpy as np
from scipy.special import jv,jvp,yv,yvp,gamma,ndtr
from scipy.integrate import quad
from scipy.spatial.distance import cdist
from scipy.optimize import brentq
beta=3+alpha
def mean(L,w=1.,active=True):
    # S(0), S'(0) after starting the stable phase with zero mean and velocity.
    if not active:return 0.,0.
    h=np.sqrt(2.25-w*w+0j)
    a,b=-1.5+h,-1.5-h
    eq=F*force/(H*w)**2
    return float((eq*(1+(b*np.exp(a*L)-a*np.exp(b*L))/(a-b))).real),float((eq*a*b*(np.exp(a*L)-np.exp(b*L))/(a-b)).real)
def modes(k,L):
    v=sqrt(1.25)
    x=k*exp(L)
    freq=np.hypot(x,1.)
    u0=x*np.sqrt(x/freq)
    j=pi/2*u0*((.5-1j*freq)*yv(v,x)+x*yvp(v,x))
    y=-pi/2*u0*((.5-1j*freq)*jv(v,x)+x*jvp(v,x))
    u=exp(-1.5*L)*(j*jv(v,k)+y*yv(v,k))
    vel=-1.5*u-k*exp(-1.5*L)*(j*jvp(v,k)+y*yvp(v,k))
    # Projection onto exp(alpha*N) in the negative-curvature phase.
    return 2**(nu-1)*gamma(nu)/k**nu*(jv(nu,k)*(vel+1.5*u)+k*jvp(nu,k)*u)
def spectrum(L,extra=True,n=8193,kmax=256):
    kmin=exp(-L) if extra else 1.
    k=np.geomspace(kmin,kmax,n)
    A=modes(k,L)
    weights=(H/(2*pi))**2*abs(A)**2
    weights[[0,-1]]*=.5
    weights*=logratio(kmax,kmin)/(n-1)
    return k,weights/weights.sum(),sqrt(weights.sum())
def logratio(a,b):return np.log(a/b)
def bound(k,w,b,r=radius):
    # Upper bound on Pr(some point <= 0) via the Step 44/45 Rice calculation.
    s=sqrt(w@k**2/3)
    h=w@k**4/5
    interior=4*pi*r**3/3*(h-s**4+h/3+s**4*b*b)/(2*pi*pi*s)
    def fun(t):
        v=sqrt((h-s**4)*sin(t)**2+(s/r)**2)
        c=-s*cos(t)/(r*v)
        return v*(sqrt(max(0.,1-c*c))+c*np.arcsin(c))
    boundary=2*r*r/pi*quad(fun,0,pi,epsabs=1.e-12)[0]+2*r*r*sqrt(2/pi)*s*s*abs(b)
    return min(1.,ndtr(-b)+.5*(interior+boundary)*exp(-b*b/2))
def calc(L,extra=True,n=8193,kmax=256):
    k,w,sd=spectrum(L,extra,n,kmax)
    x,v=mean(L)
    f0=F*force/H**2/(alpha*(alpha+beta))
    added=(beta*x+v)/(alpha+beta)
    b=(added+f0)/sd
    return (L,x,v,added+f0,sd,b,ndtr(-b),bound(k,w,b,radius*exp(L)),f0/sd,bound(k,w,f0/sd,radius*exp(L)))
def simulate(L,idx,nt=4096):
    k,w,sd=spectrum(L)
    b,bl=calc(L)[5:9:3]
    xyz=sites(8)
    d=np.rint(cdist(xyz,xyz,'sqeuclidean')).astype(np.int32)
    corr=np.sinc(np.outer(radius*exp(L)*np.sqrt(np.arange(257))/8,k)/pi)@w
    C=corr[d]
    C.flat[::len(C)+1]+=1e-12
    Lmat=np.linalg.cholesky(C)
    rng=np.random.default_rng(44001+idx)
    lo=[];hi=[]
    for i in range(0,nt,256):
        v=Lmat@rng.standard_normal((len(xyz),256))
        lo.extend(v.min(axis=0));hi.extend(v.max(axis=0))
    def counts(t):
        a=(np.array(lo)+t>0).sum()
        c=(np.array(hi)+t<0).sum()
        return [a,c,nt-a-c]
    return [L,44001+idx,nt,*counts(b),*counts(bl),*counts(-b)]
if __name__=='__main__':
    for extra in [True,False]:
        fname='extended' if extra else 'fixed'
        table=np.array([calc(L,extra) for L in np.unique(np.r_[np.linspace(0,1,41),1.5,2,3,5])])
        np.savetxt(out/(fname+'.csv'),table,delimiter=',',comments='',header='L,meanS,velocity,growing_mean,sigma,b,point_failure,upper_any_failure,b_late,upper_any_failure_late')
        for l in [0,.1,.25,.5,1,2,3,5]:
            print(fname,*calc(l,extra),flush=True)
        for lim in [.05,.01,.001]:
            t=brentq(lambda L:calc(L,extra)[7]-lim,0,1)
            print(fname,'sufficient L, failure bound',t,lim,flush=True)
    data=[]
    for j,t in enumerate([0.,.1,.25,.5,1.,2.]):
        row=simulate(t,j,8192 if j==0 else 4096)
        data.append(row)
        print('Grid',*row,flush=True)
    np.savetxt(out/'grids.csv',data,delimiter=',',comments='',fmt=['%.3f']+['%d']*11,header='L,seed,trials,early_pos,early_neg,early_mixed,late_pos,late_neg,late_mixed,reverse_pos,reverse_neg,reverse_mixed')
