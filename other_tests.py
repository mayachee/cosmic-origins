"""Cross-checks for the equal-mass late-decay example. See other_tests.md."""
from math import erf, exp, isclose, pi, sqrt
from scipy.integrate import quad
from scipy.optimize import brentq
from late_decay import (G, TD, TI, MS, MX, PORTAL, L1, Y_TARGET, supply,
                        evolve, widths, tail)
from pion_test import DARK, PROTON, RHO, YEAR, charged_rates, scale

GD, MV, EPS = .1, 1., 3.6e-6   # electromagnetic mixing, distinct from CP bias
AR, XE = (40, 18), (131, 54)
V0, VE, VESC = 238., 232., 544.  # km/s
VMAX = VESC+VE
GEV2_CM2 = .389379e-27
RHO_REF = .3


def thermal_scale(T):
    # Eq. 8, 1008.2399, with epsilon = cos(theta_W) kappa
    return .88*1.5e-8*sqrt(G/10)*T**1.5/MV


def mu(m):
    return m*DARK/(m+DARK)


def proton(eps=EPS):
    return 4/137.036*GD**2*eps**2*mu(PROTON)**2/MV**4*GEV2_CM2


def equivalent(target, eps=EPS, rho=RHO):
    """Per-nucleon cross section on a plot normalized to rho_ref."""
    a,z = target
    return proton(eps)*(z/a)**2*rho/RHO_REF


def inverse_limit(target, cross):
    return EPS*sqrt(cross/equivalent(target))


def endpoint(target, speed=VMAX):
    m = .931494*target[0]
    return 2e6*mu(m)**2/m*(speed/299792.458)**2  # keV


def speed_pdf(v):
    if not 0 < v < VMAX:
        return 0.
    x = VESC/V0
    norm = erf(x)-2*x*exp(-x*x)/sqrt(pi)
    return v*(exp(-((v-VE)/V0)**2)-exp(-(min(v+VE,VESC)/V0)**2))/(
        sqrt(pi)*V0*VE*norm)


def ideal(target, cut, eps=EPS):
    """Raw elastic recoils above an ideal energy cut per tonne-year."""
    if cut < 0:
        raise ValueError('negative threshold')
    if cut >= endpoint(target):
        return 0.
    a,z = target
    vmin = VMAX*sqrt(cut/endpoint(target))
    nuclear = proton(eps)*z*z*(mu(.931494*a)/mu(PROTON))**2
    mean = quad(lambda v: speed_pdf(v)*v*(1-(vmin/v)**2),
                vmin, VMAX, points=[VESC-VE],epsabs=1e-10)[0]
    return (1e6*6.02214076e23/a)*YEAR*(RHO/DARK)*1e5*mean*nuclear


def neutron_star(f=1.):
    """Eq. 26 of 1106.4320 for a fiducial star. Capture per species."""
    if not 0 < f <= 1:
        raise ValueError('capture fraction outside (0,1]')
    C = 2.5e25*RHO*5/(2*DARK)*f  # 220 km/s
    n = 1.4e18/1.675e-27/1e6   # baryons per cm^3
    # 10% protons, approximate neutron pion rate = half proton rate
    by,bp = [n*(.1+.9/2)*rate for rate in charged_rates(scale())]
    tau = 1/(by+bp)
    N = C*tau  # prompt annihilation and retained conversion products
    r = 140*sqrt(3/DARK)  # cm, core at 1e5 K
    ann = tail(DARK,GD,MV)[0]*GEV2_CM2*2.99792458e10/(4*pi*r**3/3)
    return C, C*1e9*YEAR, tau/YEAR, N, ann*N*tau


def monojet():
    """Approximate one channel of Fig. 4, arXiv:1411.6171."""
    assert MX == 2000.
    vis,hid = widths()
    weight = (L1/.5)**2*(3000/PORTAL)**4*hid/(vis+hid)
    return [x*weight for x in (8.,12.)]


if __name__ == '__main__':
    y = supply(2e-6)
    b,d,_,_ = evolve(ratio=4*MS*y/(3*TI),branch=.5)
    assert abs(b/Y_TARGET-1)<.02 and abs(b+d)<1e-22
    print('baryon yield, dark charge, mass',b,d,DARK)
    print('thermal proxy at TD, TI', thermal_scale(TD),thermal_scale(TI))
    print('proton cross section',proton())
    assert isclose(quad(speed_pdf,0,VMAX,points=[VESC-VE])[0],1.)
    assert thermal_scale(TD)<thermal_scale(TI)<EPS
    for target in (XE,AR):
        print('A, intrinsic SI, density-adjusted SI, max keV',target[0],
              equivalent(target,rho=RHO_REF),equivalent(target),endpoint(target))
        counts = [ideal(target,x) for x in (0.,.2,.33,.5,1.)]
        print('raw per tonne-year, cuts 0 .2 .33 .5 1 keV',counts)
        assert all(x>=y for x,y in zip(counts,counts[1:]))
        assert ideal(target,endpoint(target))==ideal(target,0,0)==0
        assert isclose(ideal(target,.33,2*EPS),4*counts[2])
        assert isclose(inverse_limit(target,equivalent(target)),EPS)
    cut = brentq(lambda x: ideal(AR,x)-ideal(XE,x),0.,.4)
    print('equal ideal rates at cut (keV)',cut)
    assert isclose(ideal(AR,cut),ideal(XE,cut))
    for ref in (3.5e-45,5e-45,2.7e-43,4.5e-43):
        e = inverse_limit(AR,ref)
        temp = TI*(e/thermal_scale(TI))**(2/3)
        assert isclose(thermal_scale(temp),e)
        print('argon curve, corresponding mixing, contact T',ref,e,temp)
    for e in (thermal_scale(TD),thermal_scale(TI),EPS,1e-5):
        print('mixing, argon effective SI',e,equivalent(AR,e))
    print('NS per species C, no loss at 1 Gyr, timescale yr, N, annihilation check',
          neutron_star())
    assert isclose(neutron_star(.1)[3],.1*neutron_star()[3])
    print('monojet fb, events for 139/fb',monojet(),[139*x for x in monojet()])
