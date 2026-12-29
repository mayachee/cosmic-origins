"""Cross-check the exact state counts, dynamics and optimization."""
from constraint import *
from itertools import product
from scipy.linalg import expm
from scipy.optimize import minimize
def check_counts():
    for n,m,d in product((1,3,5),(2,5,7),(0,1,3,6)):
        expected=np.zeros((m+n*d+1,n+1),int)
        for u in product(range(2),repeat=m+n):
            k=sum(u[:n])
            expected[sum(u[n:])+d*k,k]+=1
        assert np.array_equal(expected,counts(d,n,m))
    for d in [0,1,2,4,8,12]:
        a=scan(d)
        assert all(r['deficit']+1e-10>=binary_cost(r['ready'],.5) for r in a)
        assert a[-1]['blank']==1/512 and a[-1]['ready']==.5
        assert all(r['blank']==1/512 and r['ready']==.5 for r in a) if d==0 else True
    print('36 small systems checked against exhaustive binary strings. All 825 cutoffs passed.')
def check_unitary():
    # Fixed bath string. Use explicit |j,z> basis, including off-constraint states.
    n=3;d=2;ell=2;L=ell+n*d;B=2**n
    states=list(product(range(L+1),range(B)))
    C=np.array([ell+d*z.bit_count()-j for j,z in states])
    H=np.zeros((len(states),len(states)))
    for i,(j,z) in enumerate(states):
        for b in range(n):
            r=z^(1<<b)
            jp=j+d*(r.bit_count()-z.bit_count())
            if 0<=jp<=L:H[jp*B+r,i]=1
    assert np.array_equal(H,H.T) and np.max(abs(H*(C[:,None]-C)))==0
    good=np.flatnonzero(C==0);bad=np.flatnonzero(C!=0)
    error=0.
    for t in [-1.22,-.71,0,.23,.91,np.pi/2]:
        U=expm(-1j*t*H)
        T=transition(n,t)
        assert np.max(abs(U[np.ix_(bad,good)]))<1e-12
        for i in good:
            q=np.bincount([states[a][1].bit_count() for a in good],weights=abs(U[good,i])**2)
            error=max(error,np.max(abs(q-T[states[i][1].bit_count()])))
    assert error<1e-12
    print('Full small-system exponential vs binomial kernel. Max error',error)
def check_nine():
    # Independent 512x512 unitary on physical strings, compensated j implicit.
    X=np.array([[0.,1.],[1.,0.]])
    k=np.array([s.bit_count() for s in range(512)])
    a=counts()[:77].sum(axis=0)
    p=np.array([float(a[b]/sum(a)/comb(9,int(b))) for b in k])
    errors=[]
    for theta in (0,.122,.46,.71,1.24,np.pi/2):
        V=expm(-1j*theta*X);U=np.array([[1.]])
        for _ in range(9):U=np.kron(U,V)
        q=abs(U)**2@p
        y=(a/sum(a)).astype(float)@transition(9,theta)
        errors.append(max(abs(y-np.bincount(k,weights=q))))
    assert max(errors)<1e-12
    print('512-state check at J=76. Max error',max(errors))
def check_opt():
    for task in ['blank','majority']:
        r,p=optimize(8,task,.99)
        q=np.array([i['uniform'] for i in p]);f=np.array([i['conditional'] for i in p])
        def fun(y):
            x=softmax(y);g=np.log(x/q)
            return x@g,x*(g-x@g)
        def con(y):return softmax(y)@f-.99
        # Optimize KKT dual by a second method and check feasible primal distribution.
        g=lambda b:logsumexp(np.log(q)+b*f)-.99*b[0]
        z=minimize(g,[0.],method='BFGS',jac=lambda b:np.array([con(np.log(q)+b*f)]),tol=1e-10)
        y=np.log(q)+z.x*f
        err=abs(fun(y)[0]/np.log(2)-r['minimum_bits'])
        assert err<2e-6 and abs(con(y))<1e-8
        print(task,'dual optimization vs root, cost discrepancy',err)
def step20():
    # Noncommuting geometry, arbitrary unequal g, and a sharp geometry filter.
    rng=np.random.default_rng(42)
    R=rng.normal(size=(8,8));H=np.kron(R+R.T,np.eye(8))
    for b in (1,2,4):
        R=rng.normal(size=(8,8));H+=np.kron(R+R.T,np.eye(8)[np.arange(8)^b])
    _,V=np.linalg.eigh(H)
    F=V[:,18:38].reshape(8,8,20)[:2]
    p=(abs(F)**2).sum(axis=(0,2));p/=p.sum()
    assert max(abs(p-1/8))<1e-12
    print('Three-bit spectral shell plus geometry filter. Max deviation',max(abs(p-1/8)))
if __name__=='__main__':
    check_counts();step20();check_unitary();check_nine();check_opt()
