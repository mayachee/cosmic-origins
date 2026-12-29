"""Independent background, continuum excursion bounds, and nonlinear roll tests."""
from direct import *
from bias import *
from continuum import bound
from scipy.integrate import solve_ivp
from math import erf
# Changing from ln(a) to u. Recompute H and temperature and use dR/dt from the trace.
def bg_rhs(u,y):
    a,W=y
    return H/Gamma*sqrt(exp(-u)/a+W/a**2),a*exp(-u)
sol2=solve_ivp(bg_rhs,(0,50),(1,0),method="DOP853",rtol=1e-11,atol=1e-16,dense_output=True)
assert sol2.success
u=np.geomspace(1e-13,50,30001)
a,W=sol2.sol(u)
T=(bg.rhoi*W/bg.C)**.25/a
Hub=H*np.sqrt(np.exp(-u)/a**3+W/a**4)
RR=3*H**2*np.exp(-u)/a**3
y=pref*a**3*T**2
for i,ar in [(6,y*(3*Hub+Gamma)*RR),(7,y*np.sqrt(6)*bg.M*Hub/F),(8,y*np.minimum(v0,np.sqrt(6)*bg.M*Hub/F))]:
    print('Independent peak index, alternative, original',i,max(ar),peak(i)[i])
    assert abs(max(ar)/peak(i)[i]-1)<1e-6
print('Gravity bound whenever T <= Lambda',pref*3*H**2*(3*H+Gamma),pref*3*H**2*(3*H+Gamma)/bg.YB)
print('Rolling bound monotone after u=50 for all-energy envelope with fixed relativistic degrees of freedom')
# Compare against several nonnegative relaxation profiles. Interpolate the
# smooth forcing linearly at sub-steps with exact midpoint relaxation weights.
from scipy.integrate import trapezoid
n=np.linspace(0,end,20001)
st=state(n)
for scale in [.1,1,10,100]:
    rate=scale*(st[3]/1e6)**3 * Gamma/st[2]
    for i in (6,7,8):
        outval=0.
        for w0,target in zip(.5*(rate[:-1]+rate[1:])*np.diff(n),.5*(st[i,:-1]+st[i,1:])):
            outval+=(-np.expm1(-w0))*(target-outval)
        assert 0<=outval<=peak(i)[i]*1.00001
        print('Rate multiplier, envelope, final/peak',scale,i,outval/peak(i)[i])
# The Step 44 Kac-Rice bound extended to a shifted excursion level.
def bounds(q,hi=256):
    s,h,I,B,lower,pair=bound(0,hi)
    p=exp(-q*q/2)
    Iq=p*(I+4*pi*R**3/3*(s**4*q**2)/(2*pi*pi*s))
    Bq=p*(B+2*R**2*sqrt(2/pi)*s**2*abs(q))
    return Iq,Bq,ndtr(q)-(Iq+Bq)/2,ndtr(q)
sig=power()[2]
xi=1e-17
q=xi*factor/sig
for hi in [128,256,512]:
    print('Kmax and continuum results (fixed shift in sigma units)',hi,*bounds(q,hi))
# Correct the source onset under preparation changes.
for delay in [0,.25,.5,1.,2.]:
    qeff=q*exp(-alpha*delay)
    small=np.loadtxt(out/'base-extrema.csv',delimiter=',',skiprows=1)[:,0]
    print('Force delay, shift, fraction positive',delay,qeff,(small+qeff>0).mean())
print('Pre-equilibrated homogeneous mean with pre-mass H, shift in sigma',q*(1+beta*alpha))
# Full, unlinearized driven local equation from onset for homogeneous seeds
# chosen on the pure growing solution. This is a response check, not a spatial simulation.
for sign in [-1.,1.]:
    Q=q*sign
    amp=sig/F*np.array([-4.,-2.3,-2.2,-1.,0.,1.,2.2,2.3,4.])
    def rhs44(n,y):
        x,v=y.reshape(2,-1)
        return np.r_[v,-3*v+2*kappa/H**2*np.sin(x)*(np.cos(x)-z)+12*xi*sign*np.cos(x)]
    early=solve_ivp(rhs44,(0,8),np.r_[amp,alpha*amp],method='DOP853',rtol=1e-11,atol=1e-28,max_step=.05)
    late=solve_ivp(rhs44,(8,32),early.y[:,-1],method='DOP853',rtol=1e-10,atol=1e-15,max_step=.04)
    assert early.success and late.success
    vals=late.y[:len(amp),-1]
    assert np.all(np.sign(vals)==np.sign(amp*F/sig+Q))
    assert np.max(abs(abs(vals)-th))<1e-8
    print('Nonlinear final angles (degrees), sign',sign,np.round(np.degrees(vals),4))
print('Maximum extra work in barrier units for monotone R loss',2*xi*12*H**2/bar)
print('PASS')
