"""Alternative expressions, quadrature checks and a rescaled Step 31 evolution."""
from mass import *
from scipy.constants import G as newton, hbar, c as c_si, electron_volt
from scipy.special import kn
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from pathlib import Path
from importlib import util
from scipy.integrate import quad

# Direct SI mass density and Hubble sphere
hs=100*h/3.085677581491367e19
rho=3*hs**2/(8*pi*newton)*b_h2/h**2
bcount=rho*4*pi*(c_si/hs)**3/3/1.67262192369e-27
assert abs(bcount/NB-1)<.0005
print('SI estimate for number of baryons',bcount,'relative difference',bcount/NB-1)
for L in [1000,2*M/target,1.e10]:
    a=sqrt(26)*L/M
    Hphys=(2.5/26)/a
    rho=3*M*M*(Hphys**2+a**-2)
    assert abs(2*pi*pi*a**3*rho/(2*M/L)/budget(L)-1)<1e-12
# Integrate the decay source in temperature, independent of the yield formula.
def direct(T,g,m):
    gam=portal(m,coupling(m))[0]
    def source(temp):
        u=MH/temp
        ent=(2*pi*pi/45)*g*temp**3
        return 2*gam*MH**2*temp*kn(1,u)/(2*pi*pi*ent*temp*H(temp,g))
    return 2.742e8*m*quad(source,.1,T,epsabs=1e-20,epsrel=1e-10)[0]
arr=np.loadtxt('freeze-in.csv',delimiter=',',skiprows=1)
err=max(abs(direct(t,g,m)/c_h2-1) for t,g,m,*_ in arr[::11])
assert err<1e-9
assert abs(quad(lambda x:x**3*k1(x),0,np.inf)[0]-1.5*pi)<1e-9
print('Temperature integral spot checks. Largest relative error',err)
assert abs(quad(speed,0,vesc+ve,points=[vesc-ve])[0]-1)<1e-10
# Integrate over recoil energies first, using inverse-speed integral.
def events(m,sig):
    def spectrum(E):
        vmin=c*sqrt(mXe*E/2.e6)/mu(m,mXe)
        if vmin>vesc+ve:return 0
        inv=quad(lambda u:speed(u)/u,vmin,vesc+ve,points=[vesc-ve])[0]
        return mXe*c*c/(2e6*mu(m,mp)**2)*inv*A**2*sig
    endpoint=min(Emax(vesc+ve,m),3)
    if endpoint<=.33:return 0.
    val=quad(spectrum,.33,endpoint,epsabs=1e-65,epsrel=1e-9,points=[Emax(vesc-ve,m)])[0]
    return val*1.e5*31557600*.3/m*6.02214076e23*1.e6/A
errs=[]
for m in [2,3,5,target,6,9,10]:
    sig=portal(m,coupling(m))[2]
    errs.append(abs(events(m,sig)/recoils(m,sig)-1))
assert max(errs)<1e-7
print('Recoil spectrum vs speed integral maximum discrepancy',max(errs))
for m,lam,gam,B,sig,N in np.loadtxt('portal.csv',delimiter=',',skiprows=1):
    beta=sqrt(1-4*m*m/MH**2)
    sigma_from_width=4*width*B/(1-B)*fn**2*mp**4*unit/(v*v*MH**3*(m+mp)**2*beta)
    assert abs(sigma_from_width/sig-1)<1e-12
print('PASS all 1020 portal rows, width and scattering consistency.')
import production as old
old.L=1000.
a=old.solve()[0]
old.L=2*M/target
b=old.solve()[0]
assert np.allclose(a[2:9],b[2:9],rtol=1e-11,atol=1e-12)
assert np.isclose(a[9]/b[9],(old.L/1e3)**2)
print('Step 31 rerun with two radii, common net mean',a[6],b[6])
print('PASS energy and count scaling.')
