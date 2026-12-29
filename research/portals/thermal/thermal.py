"""Thermal contact in an illustrative two-bath model. Run with Python 3, SciPy and NumPy.
Temperatures, masses, Hubble rate and widths are in GeV. See README.md for assumptions.
"""
import csv
from math import exp, log, pi, sqrt
from pathlib import Path
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.special import kn

MPL=1.22089e19  # unreduced
ALPHA=1/137.036
MV=1.0
MD=2.513
EPS_REF=3.6e-6
SIG_REF=1.86e-43  # inherited reference, cm^2, NOT a derived normalization
T0=40.
GSTAR=86.25
LEPTONS=(0.000511,0.105658)
def width(eps):
    return ALPHA*eps**2*MV/3*sum((1+2*(m/MV)**2)*sqrt(1-4*(m/MV)**2) for m in LEPTONS)

def gas(t,m,g):
    z=m/t
    a=g*m*m*t/(2*pi*pi)
    k1,k2=kn(1,z),kn(2,z)
    # n, rho, d rho/d log T. Relativistic ideal Maxwell-Boltzmann gas, mu=0.
    return a*k2,a*t*(3*k2+z*k1),a*t*((12+z*z)*k2+3*z*k1)

def dark(t):
    nv,rv,cv=gas(t,MV,3)
    nd,rd,cd=gas(t,MD,6)  # Dirac + complex scalar including antiparticles
    return nv,rv+rd,cv+cd,(nv+nd)*t

def integrate(eps,targets=(20.,10.,5.,3.),xi=.5,method='Radau',tol=2e-8,scale=1.):
    # State = log temperatures and integral of the total trace, normalized to initial density.
    start=pi**2/30*GSTAR*T0**4+dark(T0*xi)[1]
    gamma=width(eps)*scale
    def rhs(N,state):
        t,d=exp(state[0]),exp(state[1])
        vis=pi**2/30*GSTAR*t**4
        nv,rho,cap,p=dark(d)
        H=sqrt(8*pi/3*(rho+vis))/MPL
        source=MV*gamma*(gas(t,MV,3)[0]-nv)/H
        return (-1-source/(4*vis),(-3*(rho+p)+source)/cap,exp(4*N)*(rho-3*p)/start)
    def event(end):
        def at_temp(N,state):
            return state[0]-log(end)
        at_temp.terminal=end==min(targets)
        at_temp.direction=-1
        return at_temp
    sol=solve_ivp(rhs,(0,log(T0/min(targets))+1),[log(T0),log(T0*xi),0.],
                  method=method,rtol=tol,atol=tol*0.01,events=[event(z) for z in targets])
    if not sol.success or not all(len(v) for v in sol.t_events):
        raise RuntimeError(sol.message)
    outputs=[]
    for t,ts,ys in zip(targets,sol.t_events,sol.y_events):
        N=ts[-1]
        d=exp(ys[-1][1])
        balance=exp(4*N)*(pi**2/30*GSTAR*t**4+dark(d)[1])/start-1-ys[-1][2]
        if abs(balance)>max(2.e-6,100*tol):
            raise ValueError('Energy balance check failed')
        outputs.append((d/t,balance))
    return outputs

def threshold(temp,goal=.90,xi=.5,method='Radau',tol=2e-8):
    def residual(log_eps):
        return integrate(10**log_eps,(temp,),xi,method,tol)[0][0]-goal
    return 10**brentq(residual,-9,-4.6,xtol=2e-8)

def sigma(eps):
    return SIG_REF*(eps/EPS_REF)**2

if __name__=='__main__':
    out=Path(__file__).parent
    for t in (1.5,3.,20.):
        dt=1.e-5
        num=(dark(t*exp(dt))[1]-dark(t*exp(-dt))[1])/(2*dt)
        assert abs(num/dark(t)[2]-1)<1e-8
    print("Equivalent dark coupling for the inherited reference (proton-only tree level):")
    mu=MD*0.93827/(MD+0.93827)
    print(sqrt(SIG_REF*MV**4/(4*ALPHA*mu**2*(18/40)**2*EPS_REF**2*0.389379e-27)))
    temps=(20.,10.,5.,3.)
    with (out/'temperatures.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['mixing','T_visible_GeV','T_dark_over_T_visible','argon_equiv_cm2','energy_residual'])
        for eps in (0.,1.e-7,3.e-7,5.e-7,1.e-6,EPS_REF,1.e-5):
            trial=integrate(eps,temps)
            print('eps',eps,'ratios',*[round(x,7) for x,_ in trial])
            for t,(ratio,err) in zip(temps,trial):
                writer.writerow([eps,t,ratio,sigma(eps),err])
    with (out/'thresholds.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['initial_ratio','target_ratio','T_visible_GeV','mixing_Radau','mixing_BDF','argon_equiv_cm2'])
        for xi,goal in ((.5,.9),(.5,.99),(.25,.9),(.75,.9)):
            for t in temps:
                x=threshold(t,goal,xi)
                y=threshold(t,goal,xi,'BDF',1e-9)
                assert abs(x/y-1)<1.e-5
                writer.writerow([xi,goal,t,x,y,sigma(x)])
                print(xi,goal,t,x,y,sigma(x))
    print("Reference mixing, visible temperature at first 90% crossing (GeV)")
    for rate in (1.,2.,4.):
        temp=brentq(lambda t: integrate(EPS_REF,(t,),scale=rate)[0][0]-.9,3.,30.)
        print('width scale',rate,'T',temp)
        assert abs(integrate(EPS_REF*sqrt(rate),(temp,))[0][0]-.9)<1e-6
