"""All masses and temperatures in GeV, natural units unless explicitly labeled."""
from math import pi,sqrt,erf,exp
import numpy as np
from scipy.integrate import quad
from scipy.special import k1
from scipy.optimize import brentq
from functools import lru_cache
import csv
M=2.435e18
mp=.938272
h=.674
H0=100*h/3.085677581491367e19*6.582119569e-25
c_h2=.120
b_h2=.0224
target=mp*c_h2/b_h2
NB=4*pi*(b_h2/h**2)*M*M/(mp*H0)
MH=125.
v=246.
width=.00407
fn=.308
limit=.107
unit=.38937937e-27
def budget(L,t=10):
    A=sqrt(1+.25*t*t)
    hconf=.25*t/A**2
    E=6*pi*pi*M*L*A*(1+hconf*hconf)
    return E/(2*M/L)
def portal(m,lam):
    gamma=lam**2*v**2/(16*pi*MH)*sqrt(max(0,1-4*m*m/MH**2))
    cross=lam**2*fn**2*mp**4*unit/(4*pi*MH**4*(mp+m)**2)
    return gamma,gamma/(width+gamma),cross
def coupling(m):return 2*(m/v)**2
def H(T,g):return sqrt(pi**2*g/90)*T*T/M
@lru_cache(None)
def integral(Tmax):
    return quad(lambda x:x**3*k1(x),MH/Tmax,np.inf,epsabs=1.e-12,epsrel=1.e-12)[0]
def freeze(m,Tmax,g):
    gamma=portal(m,coupling(m))[0]
    Y=45*gamma*M*integral(Tmax)/(2*pi**4*g*sqrt(pi**2*g/90)*MH**2)
    return 2.742e8*m*Y
def fit(Tmax,g):
    m=brentq(lambda x:freeze(x,Tmax,g)-c_h2,1e-6,.04,xtol=1e-15)
    lam=coupling(m)
    gam=portal(m,lam)[0]
    return m,lam,gam/H(min(Tmax,MH),g),freeze(m,Tmax,g)
A=131
mXe=A*.931494
c=299792.458
v0,vesc,ve=220.,544.,232.
norm=erf(vesc/v0)-2*(vesc/v0)*exp(-(vesc/v0)**2)/sqrt(pi)
def speed(u):
    if u<0 or u>vesc+ve:return 0.
    return u*(exp(-((u-ve)/v0)**2)-exp(-(min(vesc,u+ve)/v0)**2))/(sqrt(pi)*v0*ve*norm)
def mu(x,y):return x*y/(x+y)
def Emax(u,m):
    return (2e6*mu(m,mXe)**2/mXe)*(u/c)**2
def recoils(m,sigma,lo=.33,hi=3.):
    # Ideal xenon-131. Unit efficiency, coherent limit, sharp recoil cuts.
    scaled=sigma*(A*mu(m,mXe)/mu(m,mp))**2
    points=[vesc-ve]+[c*sqrt(E*mXe/2e6)/mu(m,mXe) for E in [lo,hi]]
    def f(u):
        e=Emax(u,m)
        if e<=lo:return 0.
        return speed(u)*u*(min(hi,e)-lo)/e
    mean=quad(f,0,vesc+ve,points=points,epsabs=1e-10)[0]*1e5
    return (1e6/A)*6.02214076e23*(.3/m)*mean*scaled*31557600
if __name__=='__main__':
    scan=np.loadtxt('step31-scan.csv',delimiter=',',skiprows=1)
    print('target, ratio, H0, baryons',target,c_h2/b_h2,H0,NB)
    print('net reference and max absolute mean charge in 45 runs',scan[33,6],max(abs(scan[:,6])))
    for L in [1000.,2*M/target]:
        print('L, mD, count ceiling, shortfall factor',L,2*M/L,budget(L),NB/budget(L))
    print('minimum L for number threshold at fixed muD=2',sqrt(NB/budget(1)))
    limlam=brentq(lambda g:portal(target,g)[1]-limit,0,.2)
    print('invisible limit on coupling near target',limlam)
    print('at target lambda gamma BR sigma Gamma/H max_keV recoils_ideal')
    for lam in [coupling(target),.005,limlam,.02]:
        gamma,B,sigma=portal(target,lam)
        print(lam,gamma,B,sigma,gamma/H(125,106.75),Emax(vesc+ve,target),recoils(target,sigma))
    print('freeze fit at 150,106.75',fit(150,106.75))
    with open('freeze-in.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['Tmax_GeV','gstar','mass_GeV','lambda','Gamma_over_H_at_min_Tmax_mh','Omega_h2'])
        for T in range(25,151):
            for g in [80.,90.,106.75]:
                w.writerow([T,g,*fit(T,g)])
    with open('portal.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['mass_GeV','lambda','width_GeV','invisible_fraction','SI_cm2','ideal_events_per_tonne_year'])
        for m in [target,5,2,3,4,6,7,8,9,10]:
            for lam in [coupling(m),*np.logspace(-6,-1,101)]:
                rr=portal(m,lam)
                w.writerow([m,lam,*rr,recoils(m,rr[2])])
