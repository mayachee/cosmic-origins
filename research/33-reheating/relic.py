"""Single complex relic. Pair annihilation and inverse production at fixed net charge."""
from reheating import *
from scipy.special import kn
from scipy.integrate import quad
from math import hypot
def bath(t,mid=.17):
    # Smooth illustrative visible pressure as in the earlier abundance calculation.
    gp,d,e=10.75,0.,0.
    for change,scale,power in [(51.,mid,4.),(24.5,1.5,3.)]:
        u=1/(1+(scale/t)**power)
        gp+=change*u
        d+=change*power*u*(1-u)
        e+=change*power**2*u*(1-u)*(1-2*u)
    w=pi*pi/90*t**4
    rho=w*(3*gp+d)
    s=w*(4*gp+d)/t
    H=sqrt(rho/3)/M
    slope=(12*gp+7*d+e)/(3*(4*gp+d))
    return s,H,slope
def freeze(m,sigma,delta=YB/c,mid=.17,method='Radau',tol=1.e-7,start=5.,stop=90.):
    def params(x):
        s,H,d=bath(m/x,mid)
        eq=m**3*kn(2,x)/(2*pi*pi*x*s)
        return s/H*d*sigma,eq
    def derivative(u,l):
        k,eq=params(exp(u))
        y=delta*exp(l[0])
        return [-k*(y+delta-eq**2/y)]
    eq=params(start)[1]
    y0=2*eq**2/(hypot(delta,2*eq)+delta)
    sol=solve_ivp(derivative,(log(start),log(stop)),[log(y0/delta)],method=method,rtol=tol,atol=tol*.001)
    assert sol.success,sol.message
    ym=delta*exp(sol.y[0,-1])
    # Neglect inverse reactions in the cold tail and integrate in temperature.
    def rate(t):
        s,H,d=bath(t,mid)
        return s/H*d/t*sigma*delta
    optical=quad(rate,0,m/stop,epsabs=1e-13)[0]
    r=ym/(ym+delta)*exp(-optical)
    minority=delta*r/(1-r)
    return np.array([m,sigma,delta,minority,2*r/(1+r),m*(delta+2*minority)/(mp*YB)])
def rate_for(m,mid=.17):
    if m>=m0*c:raise ValueError('Above floor-imposed mass cap')
    x=brentq(lambda a:freeze(m,10**a,mid=mid)[-1]-R,-10,-7,xtol=1e-9)
    return 10**x
if __name__=='__main__':
    names=['mass_GeV','sigma_v_GeV_m2','net_yield','anti_yield','pair_mass_fraction','density_ratio']
    with open('relics.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(names)
        for m in [1.,1.5,1.75,1.78,2.,m0]:
            for rate in np.logspace(-10,-7.3,28):w.writerow(freeze(m,rate))
    for mid in [.14,.17,.20]:
        rate=rate_for(1.75,mid)
        print('Crossover',mid,'GeV, rate in cm^3/s',rate*.38937937e-27*2.99792458e10)
        print('fit:',freeze(1.75,rate,mid=mid))
    for m in [1.75,m0]:
        for sig in [1e-9,1e-8,3e-8]:
            print(freeze(m,sig))
