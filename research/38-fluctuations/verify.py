"""Independent quadrature, exact special cases and direct Monte Carlo."""
from choice import *
from scipy.integrate import quad
from math import asin
from scipy.stats import norm
ref=tree()
for b,stride in [(2,3),(8,1)]:
    ps=tree(b,6*stride)
    fine=tree(b,6*stride,dx=.005,L=26.)
    assert np.allclose(fine,ps,rtol=1e-7,atol=1e-18)
    assert np.all(np.diff(ps)<0)
    print('Branch factor',b,'max relative grid change',np.max(abs(fine/ps-1)))
    if b==2:
        rho=shared/(shared+log(2)/3)
        assert abs(ps[1]-(.25+asin(rho)/(2*pi)))<1e-12
    q=quad(lambda z:np.exp(-z*z/2)/sqrt(2*pi)*ndtr(z*sqrt(shared*3/log(b)))**b,-12,12,epsabs=1e-14)[0]
    assert abs(q-ps[1])<2e-12
    for f in [0.,.01,.10,.5]:
        noise=tree(b,3*stride,f)[::stride]
        for d in range(1,4):
            if f==.5:
                assert np.isclose(noise[d],.5**(8**d),rtol=2e-12,atol=0)
print('PASS independent quadrature, bivariate Gaussian result and fully random signs up to 512 cells.')
n=120000
rng=np.random.default_rng(3801)
totals=np.zeros((3,2),dtype=int)
for batch in range(n//600):
    x=rng.normal(0,sqrt(shared),(600,1))
    for d in range(3):
        x=np.repeat(x,8,axis=1)
        x+=rng.normal(0,sqrt(log(2)),x.shape)
        totals[d,0]+=np.sum(np.all(x<0,axis=1))
        totals[d,1]+=np.sum(np.all(x>0,axis=1))
for d,(m,a) in enumerate(totals,1):
    p=ref[d]
    print(8**d,'cells, all matter / all antimatter / trials',m,a,n,'uniform either', (m+a)/n,'expected',2*p)
    assert max(abs(m-n*p),abs(a-n*p))<5*sqrt(n*p*(1-p))
print('PASS direct sampling for each sign. Probabilities describe the toy model only.')
