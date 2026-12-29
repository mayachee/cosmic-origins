from tidal import *
from scipy.special import roots_legendre
# Direct radial and angular integral of the plane wave in a ball.
nodes,weights=roots_legendre(42)
r=(nodes+1)/2
U=np.outer(r,nodes)
w=15/8*np.outer(weights*r*r*(1-r*r),weights)
def direct(y):return y*y*np.sum(w*np.cos(y*U))
assert abs(w.sum()-1)<1e-13
tests=np.r_[np.geomspace(1e-6,12,96),peak,zero,0,1/128]
errors=[]
for y in tests:
    for A in [1,1.5,2,4]:
        t=direct(y) if A==1 else quad(lambda a:a**.5*direct(y/a),1,A,epsabs=1e-13,epsrel=2e-13)[0]*1.5/(A**1.5-1)
        errors.append(abs(t-time_gain(y,A)))
print(len(errors),'direct integrals, max absolute error',max(errors))
assert max(errors)<1e-11
assert abs(direct(zero))<1e-11
assert gain(peak) > max(gain(peak-.01),gain(peak+.01))
assert abs(gain(.001)/gain(.0001)-100)<1e-5
assert abs(time_gain(1e-4,2)/1e-8-3*(1-2**(-.5))/(2**1.5-1))<1e-8
print('PASS. Normalization, cancellation, peak, small y, matter-era average.')
