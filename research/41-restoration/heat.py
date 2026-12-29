"""Cosmic Origins 41. Input energies and temperatures in GeV."""
from pathlib import Path
from math import exp,expm1,log,log1p,pi,sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.interpolate import PchipInterpolator
from numpy.polynomial.legendre import leggauss
import csv
import reheating as bg
base=Path(__file__).resolve().parent
ref=bg.evolve(1e6)
gamma,Tmax,yN,required=ref[1],ref[2],ref[5],ref[6]
M=8*bg.HI
lam=.01
f=M/sqrt(lam)
Tc=2*f
Tsp=131.7
bias=3/(32*pi)*.1*.40**2
rel=bias/required
u,_,T,_,_,_=np.loadtxt(base/'history.csv',delimiter=',',skiprows=1).T
grid=np.loadtxt(base/'trials.csv',delimiter=',',skiprows=1)
# S<0 favors ordinary baryons. Count each of the sampled sites equally.
signs=2*grid[:,11]-1
assert len(grid)==160 and np.all(grid[:,2]==257)
def make_rule(n=64):
    z=np.log(u)
    interp=PchipInterpolator(z,T)
    nodes,w=leggauss(n)
    half=np.diff(z)[:,None]/2
    times=z[:-1,None]+(nodes+1)*half
    temp=interp(times).ravel()
    x=np.exp(times)
    weights=(w*half*x*np.exp(-x)).ravel()
    assert abs(weights.sum()-1)<2e-11
    def retain(xi):
        return weights@np.sqrt(np.maximum(0.,1-(xi*temp/Tc)**2))
    return retain
keep=make_rule()
threshold=brentq(lambda xi:rel*keep(xi)-1,1e-6,1e-4,xtol=1e-16)
# Early crossing estimate. At the times of interest both expansion and decay
# are negligible. This formal crossing is not used in the delayed bound.
up=(Tc**4)*bg.C/bg.rhoi
def main():
    print('H, M, f, thermal Tc, Tmax, T at 50 lifetimes',bg.HI,M,f,Tc,Tmax,T[-1])
    print('Cold bias, needed, ratio, parent yield, baryon target',bias,required,rel,yN,bg.YB)
    print('First heating crossing, u',up,'early plus late fractional upper bound on coherent charge under instant tracking',rel*(up+exp(-50)))
    print('Full-bath bound on |Y_D| and |Y_B| with c=28/79',bias*yN*(up+exp(-50)),bias*yN*bg.c*(up+exp(-50)))
    print('Max temperature ratio avoiding restoration',Tc/Tmax)
    print('Max ratio reaching target with perfect re-alignment',threshold,'effective threshold GeV',Tc/threshold)
    print('Max lambda avoiding restoration if xi=1 and M fixed',4*(M/Tmax)**2)
    print('At fixed lambda, Tc in units of sphaleron freezeout',Tc/Tsp)
    print('Abrupt loss could meet target only if u_loss >=',-log1p(-1/rel))
    print('Exponential loss needs rate/Gamma <=',rel-1,'or rate <=',gamma*(rel-1),'GeV')
    with (base/'temperature.csv').open('w',newline='') as fp:
        w=csv.writer(fp,lineterminator='\n')
        w.writerow(['T_scalar_over_bath','threshold_bath_GeV','crosses_peak','best_coherent_fraction','fraction_of_baryon_target','abs_YB','abs_YD'])
        for xi in np.unique(np.r_[np.geomspace(1.e-7,1.,211),Tc/Tmax,threshold,1.e-5,3.e-5,6.e-5]):
            a=keep(xi)
            w.writerow([xi,Tc/xi,int(xi*Tmax>Tc),a,rel*a,yN*bias*bg.c*a,yN*bias*a])
    for xi in [1.,1.e-3,1.e-4,threshold,1.e-5,Tc/Tmax,1.e-6]:
        print('xi, best source, fraction of target',xi,keep(xi),rel*keep(xi))
    with (base/'trial-yields.csv').open('w',newline='') as fp:
        w=csv.writer(fp,lineterminator='\n')
        w.writerow(['seed','sampled_signed_fraction','relaxation_over_decay','mean_signed_YB','mean_signed_YD','fraction_of_baryon_target'])
        for rate in [0,.1,rel-1,1,10,100]:
            A=1/(1+rate)
            yD=-bias*yN*signs*A
            yB=-bg.c*yD
            print('rate, maximal target coverage, runs reaching positive target (within 1e-10 relative)',rate,rel*A,np.sum(yB>=bg.YB*(1-1.e-10)))
            w.writerows(zip(grid[:,0].astype(int),signs,np.full(len(grid),rate),yB,yD,yB/bg.YB))
if __name__=='__main__':main()
