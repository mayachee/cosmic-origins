from scale import *
from scipy.special import eval_genlaguerre,gammaln
from scipy.integrate import quad_vec
from itertools import product
def alternate(x,b):
    # Independent Laguerre representation on the half-line.
    j=np.arange(169)
    return 2*np.exp(gammaln(j+1)-gammaln(j+b+.5))*x**(2*b)*(np.exp(-.5*x*x)*eval_genlaguerre(j,b-.5,x*x))**2
def checks():
    q=np.array([.001,.01,.08,.16,.5,1])
    u=waves(q,337);F=cumulative(q,u);M=ensemble(counts(),'states')
    err=[];cdf=[];score=[]
    for b in (0,1):
        for i,x in enumerate(q):
            err.append(max(abs(alternate(x,b)-u[b::2,i]**2)))
            v=quad_vec(lambda s:alternate(s,b),0,x,epsabs=1e-13,epsrel=1e-13)[0]
            cdf.append(max(abs(v-F[b::2,i])))
            score.append(max(abs(metrics(M@v)-metrics(M@F[b::2,i]))))
        norm=quad_vec(lambda s:alternate(s,b),0,40,epsabs=1e-12,epsrel=1e-12)[0]
        assert max(abs(norm-1))<1e-10
        # Complement decoding using all 512 equally weighted input strings within each k
        # class. Check the same score as the grouped formula.
        k=np.array([i.bit_count() for i in range(512)])
        for col in (M@(u[b::2]**2)).T:
            p=col/col.sum()
            vals=np.array([p[i]/comb(9,int(i)) for i in k])
            assert abs(.5*np.maximum(vals,vals[::-1]).sum()-metrics(col)[2])<1e-12
    print('Max absolute density error for independent basis',max(err))
    print('Max absolute CDF error for quadrature',max(cdf))
    print('Max absolute conditional discrepancy',max(score))
    assert max(err+cdf+score)<1e-8
    for d in (0,1,4,8,12):
        A=counts(d=d)
        assert sum(sum(comb(9,k)*comb(96,l) for k in range(10)) for l in range(97))==2**105
        assert max(abs(metrics(A.sum(axis=1))-[1/512,.5,.5]))<1e-12
    print('State counts, normalizations and 512-pattern tests passed.')
    # Independently integrate densities in a dense uniform grid.
    for b in (0,1):
        q=np.linspace(0,1,8001)
        y=M@(waves(q,337)[b::2]**2)
        vals=metrics(cumulative_simpson(y,x=q,axis=1)[:,7::8])
        a=json.loads((root/'lab-data.json').read_text())['states'+str(b)]
        delta=np.max(abs(np.asarray(a['window']).T-vals))
        assert delta<1e-8
        print('CDF vs Simpson, b =',b,'max discrepancy',delta)
if __name__=='__main__':checks()
