from theory import *
from detector import unitary_bias
from scipy.integrate import quad
from scipy.linalg import expm
import mpmath as mp
def pol(k,a):
    k=np.array(k,dtype=float);k/=np.linalg.norm(k)
    z=np.array([0.,0.,1.]);p=np.cross(z,k)
    C=np.cos(a)*z+np.sin(a)*p;D=-np.sin(a)*z+np.cos(a)*p
    T=np.outer(C,C)-np.outer(D,D)
    assert np.max(abs(k@T))<1e-14 and abs(np.trace(T))<1e-14 and abs((T*T).sum()-2)<1e-14
    return T
def direct(N,angle,e,b,theta):
    # Integrate unreduced mode factors along eta=(-cos theta + i sin theta)*s/K.
    # The integration orientation is from s=+infinity to zero.
    H=np.sqrt(8*pi*pi*As*e);mags=np.array([1.,N,np.hypot(1.,N)])
    q,k,r=mags;K=sum(mags)
    overlap=np.sum(pol([0,N,0],0)*pol([-1,-N,0],radians(angle)))
    P=H**2/mags**3;P[0]/=4*e
    ray=(-np.cos(theta)+1j*np.sin(theta))/K
    def integrand(s):
        eta=ray*s
        scale=-1/(H*eta)
        # Three external factors times conjugate free mode derivatives.
        paired=P*mags**2*eta*np.exp(1j*mags*eta)
        return (-ray*e*H*scale**3*np.prod(paired)/q**2).imag
    result=quad(integrand,0,120,epsabs=1e-65,epsrel=2e-11,limit=300)[0]
    return 2*overlap*result/sqrt(2*(2*pi*b)**3*P.prod())
def tests():
    rows=[]
    for N in [2,8,32,128,1024]:
        for a in (0,25,45,70,90):
            for theta in [pi/6,pi/3,pi/2]:
                ref=triangle(N,a)['moment']
                v=direct(N,a,.001,1,theta)
                rows.append(dict(N=N,angle=a,contour=theta,analytic=ref,numeric=v,error=abs(v-ref)))
    save('integrals.csv',rows)
    error=max(r['error'] for r in rows)
    print('75 in-in integral comparisons, maximum absolute moment error',error)
    assert error<1e-18
    for N in (10**4,10**5,10**6):
        v=triangle(N)
        err=abs(v['response']/.002-1)
        assert err<1/N
        print('Squeezed response relative error',N,err)
    val=2*quad(lambda x:x*np.exp(-x*x/2)/sqrt(2*pi),0,np.inf,epsabs=1e-14,epsrel=1e-13)[0]
    assert abs(val**3-(2/pi)**1.5)<1e-13
    print('Three sign coefficient by quadrature',val**3)
    H=np.array([[1,1],[1,-1]])/sqrt(2)
    U=np.kron(H,np.kron(H,H))
    for x in np.linspace(-1,1,101):
        a=np.zeros(8);a[0]=1;a[7]=x;a/=np.linalg.norm(a)
        rho=np.outer(a,a);p=unitary_bias(pi/2,U@rho@U.T)
        assert abs(p-.5-2*x/(1+x*x)/8)<1e-13
        # Dephase before the basis change. Same occupation probabilities, lost coherence.
        erased=np.diag(rho.diagonal())
        assert abs(unitary_bias(pi/2,U@erased@U.T)-.5)<1e-13
    print('101 coherent and dephased basis-change comparisons passed.')
    rng=np.random.default_rng(25)
    for _ in range(24):
        A=rng.normal(size=(8,8))+1j*rng.normal(size=(8,8));rho=A@A.conj().T;rho/=rho.trace()
        t=rng.uniform(-4,4);actual=unitary_bias(t,rho)
        assert abs(actual-(.5+.5*(rho[0,0]-rho[7,7])*np.sin(t)**2))<1e-13
    print('24 general mixed states checked with a fair memory.')
    # Odd cubic dynamics: time-dependent product of two noncommuting exponentials.
    x=np.array([[0,1],[1,0]]);y=np.array([[0,-1j],[1j,0]])
    X=np.kron(x,np.kron(x,x));Y=np.kron(y,np.kron(x,x))
    init=np.diag(np.arange(1,9)/36)
    def evolve(g):
        u=expm(-1j*g*.73*Y)@expm(-1j*g*X)
        return u@init@u.conj().T
    for g in np.linspace(0,1,101):
        a,b=evolve(g),evolve(-g)
        assert np.max(abs(a.diagonal()-b.diagonal()))<1e-13
        assert abs(np.trace(X@(a+b)))<1e-13
    print('101 dynamical sign-reversal checks passed.')
    mp.mp.dps=65
    v=triangle(128);c=mp.mpf(v['sign_parity']);p=mp.mpf('.5')+c/8
    exact=sum(comb(9,k)*p**k*(1-p)**(9-k) for k in range(5,10))-.5
    print('9-copy ideal sign readout excess',mp.nstr(exact,18))
    assert abs(exact-v['ideal_nine_excess'])<1e-22
if __name__=='__main__':tests()
