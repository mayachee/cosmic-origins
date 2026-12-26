"""Finite oscillator experiment on the oscillations.py background, not full QFT."""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from oscillations import E, K, W, P, potential

PI = math.pi


def transfer(mu, j=1):
    """Conformal oscillator quadratures sampled one geometric period apart."""
    def rhs(t,y):
        a = 1+E*(1-math.cos(W*t))
        omega2 = j*j+(mu*a)**2
        x,p,u,q = y
        return p/a,-omega2*x/a,q/a,-omega2*u/a
    sol = solve_ivp(rhs,(0,P),[1.,0.,0.,1.],method='DOP853',
                    rtol=5e-13,atol=1e-14)
    if not sol.success:
        raise ArithmeticError(sol.message)
    mat = sol.y[:,-1].reshape(2,2).T
    assert abs(np.linalg.det(mat)-1)<1e-9
    return mat


def band():
    def fn(mu):
        return np.trace(transfer(mu))+2
    return brentq(fn,.68,.76),brentq(fn,.76,.85)


def evolve(mu=.76, L=1000., nmax=0, scheme="full", tol=2e-11, periods=120.5):
    """L = minimum reference radius times the reduced Planck mass.
    'full' includes the selected oscillators' zero point energies.
    'control' keeps only the instantaneous ground contribution in gravity.
    'difference' uses a finite energy and pressure difference prescription.
    """
    assert scheme in ("full","control","difference")
    C = 1/(2*PI**2*L**2)
    js = tuple(range(1,nmax+2))
    V0 = potential(1)[0]
    floor = potential(0)[0]
    def stress(a,y):
        rho = pr = num = 0.
        for i,j in enumerate(js):
            m = 4*i+4
            x,b,u,d = y[m:m+4]
            omega = math.hypot(j,mu*a)
            X = x*x+u*u
            energy = .5*(b*b+d*d+omega**2*X)
            num += j*j*(energy/omega-.5)
            if scheme=="control":
                energy,X = omega/2, .5/omega
            if scheme=="difference":
                energy -= omega/2
                X -= .5/omega
            rho += j*j*energy
            pr += j*j*(energy-(mu*a)**2*X)/3
        return C*rho/a**4,C*pr/a**4,num
    def residual(a):
        vacuum = sum(j*j*math.hypot(j,mu*a)/2 for j in js)
        source = 0. if scheme=="difference" else C*vacuum/a**4
        return 3/a**2-K/a**6-V0-source
    a0 = brentq(residual,.95,1.05,xtol=1e-15)
    y0 = [a0,0.,1.,0.]
    for j in js:
        omega = math.hypot(j,mu*a0)
        y0.extend([1/math.sqrt(2*omega),0.,0.,-math.sqrt(omega/2)])
    def rhs(t,y):
        a,H,z,v = y[:4]
        _,U,_,G = potential(z)
        R,p,_ = stress(a,y)
        out = [a*H,1/a**2-v*v/2-K/a**6-(R+p)/2,-W*v/(2*G),-3*H*v-U]
        for i,j in enumerate(js):
            m = 4*i+4
            x,b,u,d = y[m:m+4]
            f = j*j/a+mu*mu*a
            out.extend([b/a,-f*x,d/a,-f*u])
        return out
    def bounce(t,y):
        return y[1]
    bounce.direction=1
    def trap(t,y):
        a,H,z,v = y[:4]
        return min(H,1-abs(z),floor-3/a**2,V0-v*v/2-potential(z)[0])
    trap.direction=1
    trap.terminal=True
    sol = solve_ivp(rhs,(0,P*periods),y0,method="DOP853",rtol=tol,
                    atol=tol*.01,events=(bounce,trap),max_step=P/18)
    if not sol.success:
        raise ArithmeticError(sol.message)
    err,peak,frac,wr = 0.,0.,0.,0.
    for y in sol.y.T:
        a,H,z,v = y[:4]
        R,p,N = stress(a,y)
        total = 3*(H*H+1/a**2)
        err = max(err,abs(total-K/a**6-v*v/2-potential(z)[0]-R))
        peak = max(peak,R)
        frac = max(frac,R/total)
        if scheme!="control":
            x,b,u,d = y[4:8]
            wr = max(wr,abs(2*(b*u-x*d)-1))
    hist = [(t/P,y[0],*stress(y[0],y)) for t,y in
            zip(sol.t_events[0], sol.y_events[0])]
    print(f'mu={mu} L={L} nmax={nmax} {scheme} tol={tol:.0e} '
          f'returns={len(hist)-1} end/P={sol.t[-1]/P:.6f} '
          f'trap={bool(sol.status)} peak={peak:.6g} peak_fraction={frac:.6g} '
          f'constraint={err:.2g} wronskian={wr:.2g}',flush=True)
    return np.array(hist),sol


if __name__ == "__main__":
    print("First resonance bracket",band())
    for mu in [0.,.70,.76,.90]:
        mat = transfer(mu)
        print("mass, trace, spectral radius",mu,np.trace(mat),
              max(abs(np.linalg.eigvals(mat))))
        hist,sol = evolve(mu)
        if mu==.76:
            print('time/P, radius, density, pressure, occupation at minima')
            print(hist[[0,1,10,25,50,60,70,80,-1]])
    evolve(tol=2e-12)
    evolve(scheme="control")
    evolve(scheme="difference")
    evolve(nmax=3,scheme="difference")
