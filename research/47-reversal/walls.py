"""Conditional wall and false-vacuum estimates. Units in GeV."""
from protection import *
from scipy.integrate import quad,solve_ivp
from scipy.optimize import brentq
import numpy as np
# Zero-tilt wall interpolating through theta=0.
sig=2*F**2*sqrt(2*kappa)*(sin(th)-th*z)
ds=2*amp*sin(th)
num=quad(lambda t:F**2*sqrt(2*kappa)*abs(cos(t)-z),-th,th,epsabs=0,epsrel=1e-12)[0]
assert abs(num/sig-1)<1e-12
print('Tension, independent integral, split, split/barrier',sig,num,ds,ds/bar)
V=lambda x:mp.mpf(F)**2*kappa*(mp.cos(x)-z)**2-mp.mpf(amp)*mp.sin(x)
mins=[mp.findroot(lambda u:mp.diff(V,u),float(t0)) for t0 in (-th,th)]
split=V(mins[0])-V(mins[1])
print('Split redone from high precision shifted minima',float(split))
assert abs(split/ds-1)<1e-13
# Radiation-era scaling diagnostic only, A=C_ann=1. Not an inflationary network model.
cut=4*sig**2/(3*bg.M**2)
print('Hypothetical scaling requirement, actual divided by required',cut,ds/cut)
# Treat the false interior as a homogeneous spatially flat patch and put
# the true minimum at zero energy. Reuse Step 33 radiation history.
hv=sqrt(ds/(3*bg.M**2))
Teq=(ds/bg.C)**.25
Gamma=bg.evolve()[1]
L0=exp(Ne-exitN)/H
print('H_v, T_eq, geometric radius at end GeV^-1, conservative light fraction',hv,Teq,L0,1/(hv*L0))
def rhs(n,y):
    u,W,d=y
    h=sqrt(H**2*(exp(-u-3*n)+W*exp(-4*n))+hv**2)
    return Gamma/h,exp(n-u)*Gamma/h,exp(-n)/h
hist=solve_ivp(rhs,(0,42),[0,0,0],rtol=1e-11,atol=1e-16,method='DOP853',max_step=.05,dense_output=True)
assert hist.success
def balance(n):
    u,W,d=hist.sol(n)
    return bg.rhoi*(np.exp(-u-3*n)+W*exp(-4*n))/ds-1
eq=brentq(balance,0.,32.)
d=hist.sol(eq)[2]
tail=exp(-42)/hv
end=hist.y[2,-1]
print('Equality ln a, light fraction at equality, asymptotic estimate and upper tail',eq,d/L0,end/L0,tail/L0)
assert end+tail<1/hv
print('PASS. Homogeneous expansion bound, no nucleation or thermal restoration assumed.')
