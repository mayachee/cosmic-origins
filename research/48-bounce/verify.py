"""Check both backgrounds, transfer identities, mode and grid convergence."""
from bounce import *
from scipy.integrate import quad
from math import atan
def test_lqc(T=10):
    # z=t/t_B. Use one unit of acceleration d^2 S/dz^2 when test source is on.
    def f(z,y,drive):
        return (y[1],drive-z/(1+z*z)*y[1])
    result=[]
    for v,pre,post in [(0,0,0),(1,0,0),(-1,0,0),(0,1,0),(0,0,1),(0,1,-1)]:
        middle=solve_ivp(f,(-T,0),(0.,v),args=(pre,),rtol=1e-12,atol=1e-14,method='DOP853').y[:,-1]
        final=solve_ivp(f,(0,T),middle,args=(post,),rtol=1e-12,atol=1e-14,method='DOP853').y[:,-1]
        def green(y):
            return sqrt(1+y*y)*(asinh(T)-asinh(y))
        j=quad(lambda y:sqrt(1+y*y),0,T,epsabs=1e-12)[0]
        pred=2*asinh(T)*sqrt(1+T*T)*v+pre*quad(green,-T,0)[0]+post*quad(green,0,T)[0]
        assert abs(final[0]-pred)<1e-8
        assert abs(final[1]-v-(pre+post)*j/sqrt(1+T*T))<1e-9
        print('LQC v_i, pre, post, center S and v, end S and v',v,pre,post,*middle,*final)
        result.append(final)
    print('LQC displacement ratio for equal pre vs post test pulses',result[3][0]/result[4][0])
def conformal_check():
    # At m/H=sqrt(2), Y=cosh(x) S obeys Y_etaeta+Y=D sec^3(eta).
    b=atan(sinh(xs))
    t=sinh(xs)
    for early in [True,False]:
        sign=1 if early else -1
        Y=bias*(sin(b)*t+sign*cos(b)*t*t/2)
        Yeta=bias*(cos(b)*t-sign*sin(b)*t*t/2)
        S=cos(b)*Y
        V=cos(b)*(cos(b)*Yeta-sin(b)*Y)
        r=response(mass=sqrt(2),before=float(early),after=float(not early))
        assert np.max(abs(r[2:4]-[S,V]))<1e-8
        print('Conformal early or late, exact S, exact derivative, numerical G',
              'early' if early else 'late',S,V,r[-1])
    assert abs(response(mass=sqrt(2),before=1)[2]/response(mass=sqrt(2),after=1)[2]-3)<1e-8

def test_closed():
    assert abs(cosh(x33)/H-bg.ai)<1e-13 and abs(sinh(x33)-2.5/26)<1e-13
    for ti in [-.3,-xs,-2.5]:
        y=lin(1.,ti,-ti,[0.,1.],0.)
        t=-ti
        exact=cosh(t)**3*(sinh(t)/cosh(t)**2+atan(sinh(t)))
        assert abs(y[0]/exact-1)<1e-9 and abs(y[1]-1)<1e-8
        print('Closed free-field duration on each side, gain at bounce, final displacement per unit initial v',t,cosh(t)**3,exact)
    for m in [1.,2.,3.]:
        A=lin(1.,-xs,xs,np.eye(2),m*m)
        assert abs(np.linalg.det(A)-1)<2e-9
        assert abs(A[0,0]-A[1,1])<2e-9
        v=np.array([.35,-.19])
        back=lin(1.,-xs,xs,A@v*[1.,-1.],m*m)
        assert np.max(np.abs(back-v*[1.,-1.]))<1e-8
        w,err=power_closed(mass=m)
        w2,err2=power_closed(mass=m,nmax=256,tail=13.,tol=1e-11)
        rel=abs(sqrt(w.sum()/w2.sum())-1)
        assert rel<1e-6
        print('m/H, determinant, backward error, sigma change, max Wronskian error',m,np.linalg.det(A),np.max(np.abs(back-v*[1.,-1.])),rel,max(err,err2))
        for d in [.01,chi,2*chi,1.5]:
            n=np.arange(1,len(w)+1)
            assert abs(kernel(w,d)-sum(w*np.sin(n*d)/(n*sin(d))))<1e-13
    # Conservative estimate of unrenormalized finite initial band energy.
    n=np.arange(1,257)
    r=cosh(xs)
    rho=H**4*np.sum(n*n*np.sqrt((n*n-1)/r**2+1.))/(4*pi**2*r**3)
    print('Initial finite-band oscillator energy over background (256)',rho/bg.rhoi)
def grid():
    base=np.loadtxt(out/'base.csv',delimiter=',',skiprows=1)
    p=(base[:,0]>0).mean()
    q=(base[:,1]<0).mean()
    print('Coarse vs fine uniform share',((base[:,2]>0)|(base[:,3]<0)).mean(),p+q)
    print('Signed imbalance / MC standard error',(p-q)*sqrt(len(base)/(p+q)))
    print('Velocity to reach approx 95% all positive in base model (GeV^2)',np.quantile(-base[:,0],.95)*sqrt(power_closed()[0].sum())*H/response(v=1.)[-1])
    assert np.all(base[:,0]<=base[:,2]) and np.all(base[:,1]>=base[:,3])
if __name__=='__main__':
    test_lqc()
    conformal_check()
    test_closed()
    grid()
    print('PASS')
