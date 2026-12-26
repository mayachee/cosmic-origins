"""Approximate induced pion rates. See pion_test.md for matching and limitations."""
from math import expm1, hypot, isclose, log, sqrt
from calculate import PROTON, PION, pion
from late_decay import MX, MX2, L1, L2, Z1, Z2, PORTAL, R_TARGET

NEUTRON, PI0 = .939565, .134977
DARK = PROTON*R_TARGET/2
RHO = .4  # local GeV/cm^3, shared equally
YEAR = 365.25*86400
EXPOSURE = 484.0  # kt years, all water protons before selection
PROTONS = 10*6.02214076e23*1e9/18.01528  # per kt
# Visual readings from Bell et al., arXiv:2511.18722, Fig. 3.
# Incoming mass 1 GeV, scale 1 TeV. Both processes at common pion energy.
REF_Y, REF_PHI = 3.3e-40,1.25e-39  # neutron targets, cm^3/s


def scale():
    """Tree matching in TeV units. Relative phase pi/2 as in late_decay."""
    c = hypot(L1*Z1/(MX/1000), L2*Z2/(MX2/1000))/(PORTAL/1000)**2
    return c**(-1/3)


def kinematics(mn=PROTON,mpi=PION,m=DARK):
    E = ((mn+m)**2+mpi**2-m**2)/(2*(mn+m))
    p = sqrt(E*E-mpi**2)
    assert isclose(E+hypot(m,p),m+mn,rel_tol=1e-13)
    return E,p,mn*mn+mpi*mpi-2*mn*E


def reference_split():
    E,p,q2=kinematics(NEUTRON,PI0)
    final_mass=sqrt((NEUTRON+1-E)**2-p**2)
    assert isclose(final_mass**2,1+2*(NEUTRON-E)+q2)
    return 1-final_mass


def charged_rates(lam,sy=REF_Y,sp=REF_PHI):
    """Zero-speed rescaling at fixed neutron recoil, then approximate isospin."""
    k=(1+NEUTRON)/(DARK+NEUTRON)
    y=sy*k
    phi=(2*sy+(sp-2*sy)/DARK)*k
    return 2*y/lam**6,2*phi/lam**6


def spin_envelope(lam):
    """Independent check using positivity and only the fermion curve."""
    E,p,_=kinematics(NEUTRON,PI0)
    q0=NEUTRON-E
    sy=charged_rates(lam)[0]
    return tuple(2*sy*(1+(q0+sign*p)/DARK) for sign in (-1,1))


def expectation(lam,exposure=EXPOSURE,rho=RHO,efficiency=1.):
    if not 0<=efficiency<=1 or min(exposure,rho)<0 or lam<=0:
        raise ValueError('invalid exposure, density, scale or efficiency')
    rate_yr=sum(charged_rates(lam))*rho/(2*DARK)*YEAR
    count=rate_yr*PROTONS*exposure*efficiency
    return rate_yr,count,-expm1(-count)


if __name__=='__main__':
    E,p,q2=kinematics()
    assert isclose(pion(DARK,DARK),p)
    lam=scale()
    print('mass, energy, kinetic energy, momentum, q^2',DARK,E,E-PION,p,q2)
    print('ordinary momentum',(PROTON**2-PION**2)/(2*PROTON))
    print('reference absolute splitting, portal scale TeV',reference_split(),lam)
    print('charged <sigma v> for Y and Phi',charged_rates(lam))
    print('number density per species, targets per kt',RHO/(2*DARK),PROTONS)
    for eff in (1.,.3,.1):
        print('efficiency, rate/proton/year, expected, probability >=1',
              eff,*expectation(lam,efficiency=eff))
    rate,count,prob=expectation(lam)
    low,high=spin_envelope(lam)
    sy,sp=charged_rates(lam)
    assert 0<low<=sp<=high
    print('spin envelope for raw count (fixed fermion input)',
          count*(sy+low)/(sy+sp),count*(sy+high)/(sy+sp))
    print('raw Y events, raw Phi events',count*sy/(sy+sp),count*sp/(sy+sp))
    print('effective lifetime (yr), Mt yr for one raw interaction',1/rate,EXPOSURE/count/1000)
    print('one-event portal scale, ideal zero-count 90% reach (TeV)',
          lam*count**(1/6),lam*(count/log(10))**(1/6))
    print('two free hydrogen targets per molecule, raw events',count/5)
    assert isclose(expectation(2*lam)[1],count/64)
    assert isclose(expectation(lam,rho=.2)[1],count/2)
    assert 0<prob<count<1e-3
    assert isclose(expectation(lam*count**(1/6))[1],1.)
