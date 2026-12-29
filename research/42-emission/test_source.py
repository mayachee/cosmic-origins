"""Step 42. Natural units with energies in GeV. See README.md for scope."""
import numpy as np
import reheating as bg
from math import sqrt, pi, exp, log
from scipy.integrate import solve_ivp, quad
from scipy.optimize import minimize_scalar
from pathlib import Path
out=Path(__file__).parent
M1=bg.mx
M2=10*M1
MF=1e14
g=.40
Gamma,Tmax,YN,need=bg.evolve(1e6)[[1,2,5,6]]
A=sqrt(8*pi*Gamma/M1)
eps0=3*g**2*M1/(32*pi*M2)
R=eps0/need
m=8*bg.HI
f0=m/.1
f1=1e12
K=M1/sqrt(48*pi**2)
fcrit=K/sqrt(R*R-1)
zbar=5/16
inv=4.5
def cap(f):
    return R/np.hypot(1,K/f)
def values(f,t):
    # Effective real and imaginary parts in units of A. t is an angle on
    # the fixed-width ellipse, distinct from the phase of the Yukawa.
    alpha=np.cos(t)
    beta=np.sin(t)/np.hypot(1,K/f)
    B=(K*beta/f)**2
    return alpha,beta,B,2*R*alpha*beta
def fit(f):
    return .5*np.arcsin(1/cap(f))
def solve():
    # u=Gamma*t. Total radiation and the collisionless scalar energy
    # redshift in the same way. J = integral dn/E of scalar quanta.
    # Use scale factor a=exp(n). Neglect the tiny spatial curvature.
    def eq(n,s):
        u,Y,W=s
        a=exp(n)
        h=bg.HI*sqrt(exp(-u)/a**3+Y/a**4)
        rate=Gamma/h
        return (rate,rate*a*exp(-u),rate*exp(-u)/a)
    def stop(n,s): return s[0]-50
    stop.terminal=True
    sol=solve_ivp(eq,(0,12),(0,0,0),dense_output=True,events=stop,
                  method='DOP853',rtol=2.e-12,atol=1.e-16,max_step=.02)
    assert sol.success and len(sol.t_events[0])==1
    def moment(n):
        u,Y,W=sol.sol(n)
        return inv*bg.rhoi*W*np.exp(-2*n)/M1**2
    top=minimize_scalar(lambda n:-moment(n),bounds=(0,sol.t[-1]),method='bounded',options={'xatol':1e-12})
    n=np.linspace(0,sol.t[-1],1001)
    u,Y,W=sol.sol(n)
    a=np.exp(n)
    T=(bg.rhoi/bg.C*Y)**.25/a
    np.savetxt(out/'injection.csv',np.c_[n,u,T,moment(n)],delimiter=',',
               header='ln_a,Gamma_t,reference_T_GeV,J_per_unit_B3_GeV2',comments='')
    return -top.fun,top.x,sol.sol(top.x)[0],T.max()
if __name__=='__main__':
    J,n,u,peak=solve()
    print('A, eps0, required, R, width, yield',A,eps0,need,R,Gamma,YN)
    print('K, f0, fcrit, fcrit/f0',K,f0,fcrit,fcrit/f0)
    print('peak J per B3, ln a, u, T_max (sampled, exact)',J,n,u,peak,Tmax)
    print('B3 threshold for peak Hartree shift = m^2 at f0',f0**2/(3*J))
    xi=6.02191e-5
    B_equiv=xi**4/((bg.g+xi**4)*zbar)
    print('B3 at thermal equivalent temperature ratio of Step 41',B_equiv)
    for label,f,t in [('original maximum',f0,pi/4),('original tiny injection',f0,np.arcsin(sqrt(B_equiv)*np.hypot(1,f0/K))),('threshold',fcrit,pi/4),('large f fit',f1,fit(f1))]:
        x,y,B,F=values(f,t)
        lam=(m/f)**2
        E=zbar*B
        b=y*A*MF/f # mediator Yukawa d=1
        print('\n',label)
        print('f, lambda, t, a, C, b',f,lam,t,x*A,y*A/f,b)
        print('B3, energy fraction, equivalent temperature ratio',B,E,(bg.g*E/(1-E))**.25)
        print('fraction of target, YB, YD, ceiling',F,bg.YB*F,-bg.YB*F/bg.c,cap(f))
        print('peak free shift / m^2, thermal shift / m^2 (relativistic diagnostic)',
              3*B*J/f**2,(Tmax/(2*f))**2*sqrt(bg.g*E))
        print('loop scale estimate GeV, ratio of squared masses to m^2',b*MF/(4*pi),(b*MF/(4*pi*m))**2)
    fs=np.geomspace(10,1e14,601)
    np.savetxt(out/'ceiling.csv',np.c_[fs,cap(fs),np.square(m/fs)],delimiter=',',
               header='f_GeV,max_fraction_at_fixed_yield,lambda_at_fixed_m',comments='')
