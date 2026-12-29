"""Step 33. Natural units, energies in GeV, time in GeV^-1."""
from math import pi,exp,expm1,sqrt,log
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, minimize_scalar
import numpy as np
import csv
M=2.435e18
mp=.938272
h=.674
H0=100*h/3.085677581491367e19*6.582119569e-25
ob=.0224
oc=.120
T0=2.72548*8.617333262e-14
s0=2*pi**2/45*(43/11)*T0**3
YB=3*M*M*H0**2*ob/(h*h*mp*s0)
R=oc/ob
m0=R*mp
c=28/79
mx=1e12
ai=sqrt(26)*2/m0
HI=sqrt(1+(2.5/26)**2)/ai
rhoi=3*M*M*HI**2
V3=2*pi*pi
g=108.75
C=pi*pi/30*g
def geom(N,sh):
    ae=ai*exp(N)
    a0=ae*(sh/s0)**(1/3)
    return 1/(H0*a0)**2,V3*ae**3*sh,a0
def evolve(TR=1.e6,N=50,method='DOP853',tol=2.e-11,save=False):
    gamma=sqrt(C/3)*TR**2/M
    k=(ai*exp(N)*HI)**-2
    def rhs(u,y):
        b,z=y
        return HI/gamma*sqrt(exp(-u)/b+z/b**2-k), b*exp(-u)
    sol=solve_ivp(rhs,(0,50),[1,0],method=method,rtol=tol,atol=tol*1.e-4,dense_output=True)
    assert sol.success
    def state(u):
        b,z=sol.sol(u)
        T=(rhoi*z/C)**.25/b
        sh=(4/3)*C**.25*(rhoi*z)**.75
        return b,z,T,sh
    eq=brentq(lambda u: state(u)[1]/state(u)[0]-exp(-u),.01,8)
    Tmax=-minimize_scalar(lambda l:-state(exp(l))[2],method='bounded',bounds=(-30,1)).fun
    sh=state(50)[3]
    yX=rhoi/(mx*sh)
    eps=YB/(c*yX)
    K,S,a0=geom(N,sh)
    Nref=N+.5*log(K/.001)
    if save:
        with open('history.csv','w',newline='') as f:
            w=csv.writer(f)
            w.writerow(['Gamma_t','a_over_a_end','T_GeV','S_over_final','decay_fraction','radiation_fraction'])
            for u in np.geomspace(1e-11,50,501):
                b,z,T,entropy=state(u)
                w.writerow([u,b,T,entropy/sh,-expm1(-u),z/(z+b*exp(-u))])
    return np.array([TR,gamma,Tmax,state(eq)[2],sh,yX,eps,Nref,K,S,a0])
if __name__=='__main__':
    print('Thermal s0 in GeV^3, baryon yield, mass ceilings without and with conversion',s0,YB,m0,c*m0)
    print('Initial radius, density scale H_I and energy scale',ai,HI,rhoi**.25)
    names='TR_GeV,Gamma_GeV,Tmax_GeV,Teq_GeV,entropy_per_end_volume_GeV3,parent_yield,epsilon_fit,N_for_K001,K_at_N50,S_at_N50,a0_at_N50_GeV_inv'.split(',')
    rows=[evolve(10**(j/10),save=j==60) for j in range(40,81)]
    with open('reheat.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(names)
        w.writerows(rows)
    for key,val in zip(names,rows[20]):print(key,val)
    ref=rows[20]
    k,S,rad=geom(ref[7],ref[4])
    print('At fitted N, K, total bath entropy, NB, ND_min, NX',k,S,YB*S,YB*S/c,ref[5]*S)
    print('One present Hubble sphere, S and NB',4*pi*s0/(3*H0**3),4*pi*s0*YB/(3*H0**3))
    print('reference ratio to sudden decay estimate',ref[5]/(.75*1.e6/mx))
