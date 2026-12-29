"""Closed de Sitter test field. Natural units, H is the vacuum scale in GeV."""
from domains import F,H,z,kappa,th,top2,alpha,Ne,exitN,sites,out
import reheating as bg
from math import exp,log,cosh,sinh,tanh,acos,acosh,asinh,sqrt,pi,sin,cos
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import ndtr
from scipy.optimize import brentq
from pathlib import Path
import csv
x33=asinh(2.5/26)
chi=exp(-exitN)/(H*bg.ai)
xs=acosh(H*bg.ai*exp(.5))
Lref=log(cosh(xs))
# The force per unit H^2 drives canonical displacement in GeV.
bias=.01*.01*4.644723296973179e-28*1.e48/(F*H**2)
def start(L):
    return -acosh(exp(L))
def lin(n,t0,t1,init,mass2=1.,drive=0.,tol=1e-10,trace=False):
    """Velocity is dS/dx, x=Ht. mass2 is in units H^2."""
    if t0==t1:return np.array(init)
    def rhs(t,y):
        s,v=y.reshape(2,-1)
        return np.r_[v,drive-3*tanh(t)*v-((n*n-1)/cosh(t)**2+mass2)*s]
    sol=solve_ivp(rhs,(t0,t1),np.array(init).ravel(),rtol=tol,atol=tol*1e-4,
                  method='DOP853',dense_output=trace)
    assert sol.success
    if trace:return sol
    return sol.y[:,-1].reshape(np.shape(init))
def project(n,init,tail=11.,tol=1e-10):
    # Positive scaling leaves signs unchanged. Project at a finite linear time.
    return lin(n,xs,xs+tail,init,-top2/H**2,tol=tol)[0]*exp(-alpha*tail)
def response(L=Lref,mass=1.,before=0.,after=0.,s=0.,v=0.):
    b=lin(1.,start(L),0.,[s,v],mass**2,before*bias)
    u=lin(1.,0.,xs,b,mass**2,after*bias)
    return np.r_[b,u,project(1.,u)]
def power_closed(L=Lref,mass=1.,nmax=128,choice='instant',tail=11.,tol=1e-10):
    ti=start(L)
    n=np.arange(1.,nmax+1)
    w=np.sqrt((n*n-1)/cosh(ti)**2+mass**2)
    # Orthonormal harmonics on the unit S3.
    u=H/np.sqrt(2*cosh(ti)**3*w)+0j
    drift=0. if choice=='instant' else -tanh(ti)
    v=(drift-1j*w)*u
    u,v=lin(n,ti,xs,[u,v],mass**2,tol=tol)
    err=np.max(abs(-2*cosh(xs)**3*(v*u.conjugate()).imag/H**2-1))
    assert err<3e-6
    coeff=project(n,[u,v],tail,tol)
    weights=n*n*abs(coeff)**2/(2*pi*pi)
    return weights,err
def kernel(w,d):
    # Chebyshev U_(n-1)(cos d) = sin(nd)/sin(d)
    x=np.cos(d)
    a,b=0.,0.
    for j in range(len(w),0,-1):
        a,b=w[j-1]/j+2*x*a-b,a
    return a
def stats(L=Lref,mass=1.,nmax=128,choice='instant'):
    w,err=power_closed(L,mass,nmax,choice)
    sd=sqrt(w.sum())
    pos=response(L,mass,s=1.)[-1]
    vel=response(L,mass,v=1.)[-1]
    past=response(L,mass,before=1.)[-1]
    future=response(L,mass,after=1.)[-1]
    return np.array([L,mass,sd,w[0]/w.sum(),pos,vel,past,future,past/sd,future/sd,ndtr(past/sd),ndtr(future/sd),err])
if __name__=='__main__':
    print('Reference x33, x_switch, ln a_switch/a_bounce, angular radius, H, force/H^2',x33,xs,Lref,chi,H,bias)
    for name,kw in [('zero',{}),('position',dict(s=1.)),('velocity',dict(v=1.)),('contraction pulse',dict(before=1.)),('expansion pulse',dict(after=1.)),('both',dict(before=1.,after=1.))]:
        print(name,'bounce S,v, release S,v, projected G',*response(**kw))
    header='L_contract,stable_mass_over_H,sigma_GeV,zero_mode_power_share,position_transfer,velocity_transfer,G_pre_GeV,G_post_GeV,b_pre,b_post,point_pre,point_post,wronskian_err'
    rows=[]
    for L,mass in [(Lref,1.),(0.,1.),(.25,1.),(1.,1.),(2.,1.),(3.,1.),(Lref,.5),(Lref,1.5),(Lref,2.),(Lref,3.),(Lref,4.)]:
        row=stats(L,mass)
        print('scan',*row,flush=True)
        rows.append(row)
    np.savetxt(out/'scan.csv',rows,delimiter=',',header=header,comments='')
