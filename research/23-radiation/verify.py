"""Independent partition, constrained sum, oscillator and large-cutoff checks."""
from experiment import *
from tensor import coeffs,multiplicity
import mpmath as mp
from scipy.integrate import quad
def partitions(N):
    w=[1]+[0]*N
    # Add one entire frequency shell at a time using stars and bars.
    for n in range(3,N+1):
        g=sum(2*(2*l+1) for l in range(2,n))
        assert g==multiplicity(n)
        u=w.copy()
        for h in range(1,N//n+1):
            c=comb(g+h-1,h)
            for i in range(0,N-n*h+1):u[i+n*h]+=w[i]*c
        w=u
    return w
def high_precision():
    mp.mp.dps=55
    D=partitions(180)
    assert D==coeffs(180)
    print('Independent tensor counts agree for energies 0–180.')
    J=4096
    # Direct sum in total j, without the production code's shifted cumulative sums.
    # With cap 1%, the largest needed F is 83. Precompute the continuous density.
    a=mp.mpf(4)/3*(2*mp.pi**4/15)**mp.mpf('0.25')
    rho=[mp.exp(a*(i+mp.mpf('.5'))**mp.mpf('.75')) for i in range(2*(J+72)+1)]
    weights=[mp.fsum(D[f]*rho[2*i-f] for f in range(2*i//100+1)) for i in range(J+73)]
    for scope in ['total','bath']:
        counts=[]
        for k in range(10):
            top=J if scope=='total' else J+8*k
            counts.append(comb(9,k)*mp.fsum(weights[j-8*k] for j in range(8*k,top+1)))
        P=[c/mp.fsum(counts) for c in counts]
        exact=mp.fsum(P[:5]);print(scope,'majority',mp.nstr(exact,24),'blank',mp.nstr(P[0],24))
        calc=scan(background(0,'photon',.01)[0],0)[scope=='bath'][-1]
        assert abs(calc[1]-float(exact))<1e-11 and abs(calc[0]-float(P[0]))<1e-11
def windows():
    # Direct wave function integration instead of analytic CDF.
    def density(x,n):
        p=0.;u=np.sqrt(2)*np.pi**(-.25)*np.exp(-x*x/2)
        for i in range(1,n+1):p,u=u,np.sqrt(2/i)*x*u-np.sqrt((i-1)/i)*p
        return u*u
    err=[]
    for b in (0,1):
        for Q in (.08,1.):
            w=window(4168,b,Q)
            for m in (0,16,76,256,4096):
                v=quad(density,0,Q,args=(2*m+b,),epsabs=1e-12,epsrel=1e-10,limit=200)[0]
                err.append(abs(w[m]-v))
    print('Largest window error vs quadrature',max(err))
    assert max(err)<1e-10
def large():
    # Vacuum tensor sector only. Evaluate the entire photon sum back to m=0.
    rows=[]
    for J in [4096,16384,65536,262144,1048576,4194304,16777216]:
        top=A*(2*J+.5)**.75
        # Sum positive terms relative to the last one, in chunks.
        tails=np.exp(A*(2*np.arange(J,J-72,-1)+.5)**.75-top)
        common=0.
        for start in range(0,J-71,200000):
            m=np.arange(start,min(J-71,start+200000))
            common+=np.exp(A*(2*m+.5)**.75-top).sum()
        count=C*np.array([common+tails[8*k:].sum() for k in K])
        p=count/count.sum()
        rows.append(dict(J=J,blank=p[0],majority=p[:5].sum()))
    save('large-cutoffs.csv',rows)
def smooth():
    # Direct finite product-space sums also factorize under a common m truncation.
    v=background(0,'photon',.01,500)[0]
    err=[]
    for beta in [.001,.05,.09867517327360069,.20]:
        for w in [0,.25,.5,1]:
            raw=np.log(C)[None,:]+v[:,None]-beta*((2*np.arange(len(v))+.5)[:,None]+16*w*K[None,:])
            p=np.exp(raw-raw.max()).sum(axis=0);p/=p.sum()
            err.append(max(abs(scores(p)-canonical(beta,weight=w))))
    print('Smooth prior discrepancy',max(err));assert max(err)<1e-11
if __name__=='__main__':
    high_precision();smooth();large();windows()
