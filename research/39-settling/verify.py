"""Validation by exact Brownian limit, resolution changes, direct sign sampling."""
from field import *
def metric(t,p):
    return np.array([np.interp(shared,t,p),np.interp(.5,p,t),np.interp(.9,p,t)])
t,p,_=evolve(0.,8,edge=44)
exact=2/pi*np.arcsin(np.sqrt(t/total))
err=np.max(abs(p[10:-10]-exact[10:-10]))
print('Free diffusion check, max abs error except 10 endpoints',err)
assert err<.0005
for L in [4,8,16]:
    t,p,_=evolve(.05,L)
    t2,p2,edge=evolve(.05,L,dx=.02,nsteps=4800,edge=36)
    d=abs(metric(t,p)-metric(t2,p2))
    print('L, grid changes in exit probability and 50/90% times',L,*d)
    assert np.all(d<[.0001,.01,.01]) and edge<1e-12
    ou=2/pi*np.arcsin(np.sqrt(np.expm1(-.1*t)/expm1(-.1*total)))
    assert np.max(p-ou)<.0005
print('Linear comparison at exit',np.interp(shared,t,ou))
rng=np.random.default_rng(39)
L=8
a=.05
M=50000
x=np.zeros(M)
# Independent Euler-Maruyama test. The identity E[sign(X_t)sign(X_T)]
# = P(no zero between t and T) follows from sign symmetry at the first zero.
def advance(x,span):
    n=int(np.ceil(span/.025))
    dt=span/n
    for i in range(n):
        x+=a*x*(1-x*x/L**2)*dt+sqrt(dt)*rng.standard_normal(M)
    return x
times=[shared,10.,25.,40.,total]
samples=[]
previous=0.
for now in times:
    advance(x,now-previous)
    samples.append(np.sign(x))
    previous=now
t,p,_=evolve(a,L)
for now,y in zip(times[:-1],samples[:-1]):
    sample=y*samples[-1]
    val=np.interp(now,t,p)
    se=sample.std()/sqrt(M)
    print('N, Monte Carlo, PDE, simulated standard error',now,sample.mean(),val,se)
    assert abs(sample.mean()-val)<5*se+.001
print('End fractions, matter and antimatter',np.mean(x<0),np.mean(x>0))
b,lo,I,hi=bound(.05,9,step=.00025)
print('Refined envelope bracket (not lower bound on actual agreement)',lo,I,hi)
assert hi<2.63e-7
print('PASS. No rare global events are inferred by Monte Carlo.')
from scipy.optimize import brentq
for q in [.5,.9]:
    a0=brentq(lambda a:expm1(-2*a*shared)/expm1(-2*a*total)-np.sin(.5*pi*q)**2,1e-6,1)
    print('Persistence goal, necessary alpha, squared mass / H^2 at minimum',q,a0,6*a0)
