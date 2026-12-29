"""Two thermal baths and asymmetric relics. Natural units, energies in GeV."""
from math import sqrt, exp, log, pi, hypot
from scipy.integrate import solve_ivp
from scipy.special import kn

MPL,ALPHA=1.22089e19,1/137.036
MD,MV,MP,MX=2.513,1.,0.93827,2000.
GREF=0.11558491370940188
T0=40.
TARGET=8.7e-11
Y0=1.e-6  # X + anti-X per initial unit of visible entropy
BR=0.5    # combined fraction of decays into Y Phi or conjugate
UNIT=1.e-10
def visible(t):
    # Toy pressure, p = pi^2/90 g_p(T) T^4. Derivatives in ln T.
    g,g1,g2=10.75,0.,0.
    for change,mid,n in [(51.,.17,4.),(24.5,1.5,3.)]:
        r=1/(1+(mid/t)**n)
        g+=change*r
        g1+=change*n*r*(1-r)
        g2+=change*n*n*r*(1-r)*(1-2*r)
    c=pi*pi/90*t**4
    return c*(3*g+g1),c*g,c*(12*g+7*g1+g2)
def entropy(t):
    rho,p,_=visible(t)
    return (rho+p)/t

def gas(t,m,g):
    z=m/t
    fac=g*m*m*t/(2*pi*pi)
    k1,k2=kn(1,z),kn(2,z)
    n=fac*k2
    e=t*(3+z*k1/k2)
    cap=fac*t*((12+z*z)*k2+3*z*k1)
    return n,e,cap

def hubble(rho):
    return sqrt(8*pi*rho/3)/MPL
def width(eps):
    return ALPHA*eps**2*MV/3*sum((1+2*(m/MV)**2)*sqrt(1-4*(m/MV)**2)
                                 for m in (.000511,.105658))
def sigma_argon(eps,g):
    mu=MD*MP/(MD+MP)
    return 4*ALPHA*g**2*eps**2*mu**2*(18/40)**2/MV**4*.389379e-27
def annihilation(g):
    return g**4/(16*pi*MD**2)*sqrt(1-(MV/MD)**2)

def run(eps,bias,g=GREF,xi=.5,tdc=1.,switch=.17,end=.02,method='Radau',
        tol=2e-8,y0=Y0,rate_scale=1.):
    """Use exact chemical equilibrium at high T, then evolve two minority abundances."""
    if not 0<=bias<min(BR,1-BR): raise ValueError('Invalid mean charge per decay')
    gamma=hubble(visible(tdc)[0])
    gamma_v=width(eps)*rate_scale
    rate=annihilation(g)
    si=entropy(T0)
    def data(N,state):
        tv,td=exp(state[0]),exp(state[1])
        dens=si*exp(-3*N)
        delta=state[3]*UNIT*dens
        nx=y0*exp(-state[2])*dens
        rv,pv,cv=visible(tv)
        nv,ev,cap=gas(td,MV,3)
        n,e,ce=gas(td,MD,1)
        de=ce/n-e*e/td
        n0=(2*n,n)  # thermal abundance per particle, excluding antiparticles
        equilibrium=len(state)==5
        if equilibrium:
            nt=[hypot(delta,2*j) for j in n0]
        else:
            nt=[2*z*UNIT*dens+delta for z in state[5:]]
        r_dark=nv*ev+sum(nt)*e
        p_dark=(nv+sum(nt))*td
        total=rv+r_dark+MX*nx
        pressure=pv+p_dark
        return (tv,td,dens,delta,nx,rv,pv,cv,nv,cap,n0,e,de,nt,r_dark,p_dark,total,pressure)
    initial=[log(T0),log(xi*T0),0.,0.,0.]
    initial_energy=data(0.,initial)[-2]
    def ode(N,state):
        (tv,td,dens,delta,nx,rv,pv,cv,nv,cap,n0,e,de,nt,rd,pd,total,pressure)=data(N,state)
        h=hubble(total)
        decays=nx*gamma/h
        J=MV*gamma_v*(gas(tv,MV,3)[0]-nv)/h
        dvisible=(-3*(rv+pv)-J+(1-BR)*MX*decays)/cv
        rhs=-3*(rd+pd)+J+BR*MX*decays
        cap+=sum(nt)*de
        extra=[]
        if len(state)==5:
            for count,neq in zip(nt,n0):
                cap+=4*neq**2/count*e**2/td
                rhs-=e*(delta/count)*(bias*decays-3*delta)
        else:
            for z,neq in zip(state[5:],n0):
                minority=z*UNIT*dens
                collision=rate/h*(minority*(minority+delta)-neq**2)
                extra.append(((BR-bias)*decays/2-collision)/(UNIT*dens))
                rhs-=e*(BR*decays-2*collision)
            rhs+=3*e*sum(nt)
        return [dvisible,rhs/cap,gamma/h,bias*decays/(UNIT*dens),
                exp(4*N)*(total-3*pressure)/initial_energy]+extra
    def solve(start,state,target):
        def until(N,v): return v[0]-log(target)
        until.terminal=True
        until.direction=-1
        s=solve_ivp(ode,(start,12.),state,method=method,events=until,rtol=tol,
                    atol=tol*1.e-4,dense_output=True,max_step=.06)
        if s.status!=1: raise RuntimeError(s.message)
        return s
    early=solve(0.,initial,switch)
    N,st=early.t[-1],early.y[:,-1]
    dd=data(N,st)
    extra=[2*neq**2/(n+dd[3])/(dd[2]*UNIT) for n,neq in zip(dd[13],dd[10])]
    late=solve(N,[*st,*extra],end)
    N,st=late.t[-1],late.y[:,-1]
    tv,td,dens,delta,*rest=data(N,st)
    energy_err=abs(exp(4*N)*rest[-2]/initial_energy-1-st[4])
    expected=bias*y0*(1-exp(-st[2]))
    charge_err=abs(st[3]*UNIT-expected)/max(expected,TARGET)
    if min(st[5:]) < -1.e-8: raise RuntimeError("Negative minority density")
    minor=sum(max(0,z) for z in st[5:])*UNIT*dens
    # Each dark species has charge -1/2. Ratio uses proton mass per observed baryon.
    pair_fraction=minor/(minor+delta) if minor+delta>0 else 0
    ratio=2*MD/MP*(1+minor/delta) if bias else float("nan")
    # Extrapolate remaining s-wave annihilations after the 20 MeV checkpoint.
    # At constant g*, the optical depth from then to infinite scale factor
    # is rate * delta_end / H_end. The ratio n_minus/n_plus decays exponentially.
    if bias:
        ft=exp(-rate*delta/hubble(rest[-2]))
        r_tail=[(z*UNIT*dens)/(z*UNIT*dens+delta)*ft for z in map(lambda v:max(v,0.),st[5:])]
        residual=sum(r/(1-r) for r in r_tail)
        pair_tail=residual/(1+residual)
        ratio_tail=2*MD/MP*(1+residual)
    else:
        pair_tail,ratio_tail=1.,float("nan")
    return dict(eps=eps,gD=g,bias=bias,initial_temp_ratio=xi,T_decay_ref=tdc,
        rate_scale=rate_scale,initial_parent_yield=y0,
        YB=delta/entropy(tv),ratio_at_end=ratio,symmetric_at_end=pair_fraction,
        ratio=ratio_tail,symmetric_fraction=pair_tail,
        sigma_Ar_cm2=sigma_argon(eps,g),entropy_gain=entropy(tv)/dens,
        final_parent_fraction=exp(-st[2]),dark_visible_T_at_switch=exp(early.y[1,-1])/switch,
        energy_residual=energy_err,charge_residual=charge_err)
