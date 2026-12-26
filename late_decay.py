"""Late nonthermal hylogenesis test. All masses in GeV. See late_decay.md."""
from math import exp, hypot, isclose, pi, sqrt
import numpy as np
from scipy.integrate import solve_ivp
from scipy.special import kve
from scipy.optimize import brentq

MP, PROTON = 2.435e18, 0.93827
Y_TARGET, R_TARGET = 8.7e-11, .120/.0224
MS, MX, MX2, PORTAL = 6000., 2000., 10000., 12000.
Z1, Z2, L1, L2 = .02, 1., 1., 1.
TI, TD, G = 20., 3., 75.
R0 = .04


def bias(phase_sine=1., lam2=L2):
    # Leading hierarchical expression, hidden-width dominance.
    return (MX/PORTAL)**4*(MX/MX2)*L1*lam2*Z2/Z1*phase_sine/(256*pi**3)


def widths():
    return (3*L1**2*MX**5/(1024*pi**3*PORTAL**4),Z1**2*MX/(16*pi))


def wash_temperature():
    # Eq. 6 of arXiv:1008.2399. Orthogonal complex coupling phases.
    c = hypot(L1*Z1/(MX/1000),L2*Z2/(MX2/1000))/(PORTAL/1000)**2
    return 2*c**(-.4)


def evolve(ratio=R0,td=TD,branch=.5,eps=None,tw=None,tol=2e-11):
    """A = a/a_i, R = rho_rad*A^4/rho_rad_i, u = Gamma_S*(t-t_i).
    b and d are signed comoving charges per unit initial entropy.
    Optional damping is a sensitivity model, not a collision calculation.
    """
    if eps is None:
        eps=bias()
    if not 0<=branch<=1 or not 0<=ratio:
        raise ValueError("unphysical branching or abundance")
    YSi = .75*ratio*TI/MS

    def rhs(u,y):
        A,R,b,d=y
        h=(TI/td)**2*sqrt(R/A**4+ratio*exp(-u)/A**3)
        T=TI*R**.25/A
        source=eps*2*branch*YSi*exp(-u)
        loss=0 if tw is None else (T/td)**2*(T/tw)**5*(b-d)/2
        return [A*h,ratio*A*exp(-u),source-loss,-source+loss]

    sol=solve_ivp(rhs,(0.,40.),[1.,1.,0.,0.],rtol=tol,
                  atol=[tol*.01,tol*.01,tol*1e-13,tol*1e-13],
                  method='DOP853',max_step=.25,dense_output=True)
    if not sol.success:
        raise ArithmeticError(sol.message)
    A,R,b,d=sol.y[:,-1]
    dilution=R**.75
    assert abs(b+d)<1e-22
    if tw is None:
        assert isclose(b,eps*2*branch*YSi*(1-exp(-40)),rel_tol=1e-9,abs_tol=1e-25)
    return b/dilution,d/dilution,dilution,sol


def tail(mass,g_dark=.1,m_vector=1.,T0=.05,T1=.01,g=10.75):
    """One dark species, illustrative nonrelativistic annihilation limit.
    With no inverse production, n_minority/n_majority drops by exp(-optical_depth).
    """
    cross=g_dark**4/(16*pi*mass**2)*sqrt(1-(m_vector/mass)**2)
    depth=Y_TARGET*cross*(2*pi*pi*g/45)*MP*(T0-T1)/sqrt(pi*pi*g/90)
    return cross,exp(-depth)


def supply(coupling=0.,inverse=True,reverse=True,tol=1e-10):
    """Radiation-era production of S, Maxwell-Boltzmann kinetic closure.
    One real bath degree of freedom with quartic interaction -coupling*S^2*r^2/4.
    """
    high=106.75
    s_m=2*pi*pi/45*high*MS**3
    h_m=sqrt(pi*pi*high/90)*MS**2/MP
    dec=sqrt(pi*pi*G/90)*TD**2/MP/h_m
    def rhs(x,y):
        k2=kve(2,x)
        R=kve(1,x)/k2
        eq=45*x*x*exp(-x)*k2/(4*pi**4*high)
        ann=coupling**2*R**2/(64*pi*MS**2)
        pairs=s_m/h_m/x**2*ann*(eq**2-reverse*y[0]**2)
        return [pairs+dec*x*R*(inverse*eq-y[0])]
    sol=solve_ivp(rhs,(1e-5,MS/TI),[0.],method='DOP853',rtol=tol,atol=1e-20)
    if not sol.success:
        raise ArithmeticError(sol.message)
    return sol.y[0,-1]


def production():
    target=.75*R0*TI/MS
    only=supply()
    fit=brentq(lambda g:supply(g)-target,0.,3e-6,xtol=1e-16)
    print('inverse decay only, target, deficit, quartic fit',only,target,target/only,fit)
    print('yield ignoring reverse pair annihilation',supply(fit,reverse=False))
    assert isclose(supply(fit,tol=1e-12),target,rel_tol=1e-8)
    for g in [0.,1e-6,1.5e-6,2e-6,fit,2.5e-6]:
        ys=supply(g)
        r=ys*4*MS/(3*TI)
        b=evolve(ratio=r,branch=.5)[0]
        print('quartic, initial yield, final YB for half branching, needed B',g,ys,b,Y_TARGET/(2*b))
    return fit


def run():
    production()
    assert 2*MX < MS < MX+MX2
    gv,gd=widths()
    br=gv/(gv+gd)
    assert 0<=br-abs(bias()) and br+abs(bias())<=1
    print('visible width, hidden width, mean visible branching',gv,gd,br)
    print('epsilon, transfer scale',bias(),wash_temperature())
    print('source width',sqrt(pi*pi*G/90)*TD**2/MP)
    base,_,D,_=evolve()
    top,_,_,sol=evolve(branch=1)
    B=Y_TARGET/top
    assert 0<B<1
    y,d,_,_=evolve(branch=B)
    assert isclose(y,Y_TARGET,rel_tol=1e-9)
    assert isclose(evolve(branch=B,tol=1e-12)[0],y,rel_tol=1e-9)
    assert evolve(eps=bias(lam2=0))[0]==0
    assert evolve(eps=bias(0))[0]==0
    assert isclose(evolve(eps=bias(-1))[0],-base,rel_tol=1e-9)
    u=np.geomspace(.0001,40,2000)
    A,R,_,_=sol.sol(u)
    print('peak S to radiation',max(R0*A*np.exp(-u)/R))
    print('B=.5, max yield, dilution, B fit, signed final yields',base,top,D,B,y,d)
    print('implied X plus anti-X per final entropy',y/bias())
    print('fixed B and half CP, early washing proxy, strong washing proxy',
          evolve(branch=B,eps=bias(.5))[0],evolve(branch=B,tw=wash_temperature())[0],
          evolve(branch=B,tw=2)[0])
    for td in [1.,3.,6.]:
        print('decay scale, fixed B yield, needed B',td,
              evolve(td=td,branch=B)[0],Y_TARGET/evolve(td=td,branch=1)[0])
    for r in [.01,.02,.04,.08]:
        print('initial ratio, B needed',r,Y_TARGET/evolve(ratio=r,branch=1)[0])
    m=PROTON*R_TARGET/2
    print('cold DM ratio, required Y+Phi mass, equal masses',R_TARGET,2*m,m)
    for g in [.05,.10]:
        print('dark coupling, cross section, ratio suppression',g,*tail(m,g))
    print('max survival loss at full branching',1-B)


if __name__=='__main__':
    run()
