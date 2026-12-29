"""Charge production in a decaying pressureless background, natural units (GeV)."""
from domains import F,H,th,kappa,z,out
import reheating as bg
from math import exp,sqrt,pi,log
from scipy.integrate import solve_ivp
from scipy.optimize import minimize_scalar
import numpy as np
ref=bg.evolve()
Gamma,Tmax,S=ref[1],ref[2],ref[4]
chi=13/6 # free Weyl gas with B-L charges and no right handed neutrinos
pref=bg.c*chi/S
bar=kappa*(1-z)**2
v0=sqrt(2*bar*(1.042e-14+1.e-22))
def rhs(n,v):
    u,Y=v
    h=H*sqrt(exp(-u-3*n)+Y*exp(-4*n))
    r=Gamma/h
    return [r,r*exp(n-u)]
def stop(n,v):return v[0]-50
stop.terminal=True
sol=solve_ivp(rhs,(0,12),(0.,0.),method='DOP853',rtol=1e-12,atol=1e-16,
        events=stop,max_step=.01,dense_output=True)
assert sol.success and len(sol.t_events[0])==1
end=sol.t[-1]
def state(n):
    u,Y=sol.sol(n)
    h=H*np.sqrt(np.exp(-u-3*n)+Y*np.exp(-4*n))
    T=(bg.rhoi*np.maximum(Y,0)/bg.C)**.25*np.exp(-n)
    R=3*H**2*np.exp(-u-3*n)
    dot=-(3*h+Gamma)*R
    obs=pref*np.exp(3*n)*T*T
    vmax=np.sqrt(6)*bg.M*h/F
    return np.array([n,u,h,T,R,dot,obs*(-dot),obs*vmax,obs*np.minimum(v0,vmax)])
def peak(i):
    grid=np.linspace(0,end,4097)
    idx=np.argmax(state(grid)[i])
    r=minimize_scalar(lambda n:-state(n)[i],bounds=(grid[max(0,idx-1)],grid[min(idx+1,4096)]),method='bounded',options={'xatol':1e-12})
    return state(r.x)
if __name__=='__main__':
    print('H, Gamma, Tmax, final entropy, target, v0',H,Gamma,Tmax,S,bg.YB,v0)
    print('Instant peak temperature, time at peak',peak(3)[3],peak(3)[1])
    print('Columns ln(a), Gamma*t, H, T, R, Rdot, grav times Lambda^2, rolling all-energy, rolling settled')
    for i in (6,7,8):
        p=peak(i)
        print('Max for column',i,*p)
    G=peak(6)[6]
    for M in [Tmax,10*Tmax,1.e12,bg.M]:
        print('Lambda, upper baryon yield, fraction of target',M,G/M**2,G/M**2/bg.YB)
    print('Formal scale to reach target GeV, ratio to Tmax',sqrt(G/bg.YB),sqrt(G/bg.YB)/Tmax)
    for i in [7,8]:print('Angular upper yield and fraction of target',peak(i)[i],peak(i)[i]/bg.YB)
    print('Critical susceptibility ratio to beat gravitational bound',bg.YB*Tmax**2/G)
    np.savetxt(out/'history.csv',state(np.linspace(0,end,1001)).T,delimiter=',',comments='',header='ln_a,Gamma_t,H_GeV,T_GeV,R_GeV2,Rdot_GeV3,Ygrav_times_Lambda2,Yroll_energy,Yroll_settled')
