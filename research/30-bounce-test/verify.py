"""Independent checks of the finite interval, analytic identities and bounce scan."""
from bounce import *
import sympy as sy
import mpmath as mp
from scipy.integrate import solve_ivp
def mechanics():
    b,h=sy.symbols('b h',positive=True)
    c=sy.sqrt((sy.Rational(1,2)+2/sy.sqrt(5))/7)
    I=2*b**2+2*h**2/3
    W=1/(2*b)+2/sy.sqrt(b*b+h*h)
    at={b:1,h:2}
    slope=lambda f:sy.simplify(c*(2*sy.diff(f,b)-3*sy.diff(f,h)).subs(at))
    assert slope(I)==0 and sy.simplify(7*c*c-W.subs(at))==0
    assert sy.simplify(slope(W)-c*(-1+8/(5*sy.sqrt(5))))==0
    assert slope(sy.sqrt(I)*W)<0
    print('Three bodies, exact slope of shape factor',slope(sy.sqrt(I)*W),float(slope(sy.sqrt(I)*W)))
    # Independently integrate the six coordinates and six velocities.
    c=float(c)
    init=np.array([[-1,-2/3],[1,-2/3],[0,4/3],[-2*c,c],[2*c,c],[0,-2*c]]).ravel()
    def rhs(t,z):
        x=z[:6].reshape(3,2)
        d=x[None,:,:]-x[:,None,:]
        a=(d/((d*d).sum(axis=2)+np.eye(3))[:,:,None]**1.5).sum(axis=1)
        return np.r_[z[6:],a.ravel()]
    def block(end):
        sol=solve_ivp(rhs,(0,end),init,t_eval=np.linspace(0,end,201),method='DOP853',rtol=1e-12,atol=1e-14)
        assert sol.success
        X=sol.y[:6].T.reshape(-1,3,2)
        V=sol.y[6:].T.reshape(-1,3,2)
        w=sum(1/np.linalg.norm(X[:,i]-X[:,j],axis=1) for i,j in [(0,1),(0,2),(1,2)])
        r=np.linalg.norm(X,axis=(1,2))
        e=.5*(V**2).sum(axis=(1,2))-w
        return np.column_stack([sol.t,r,w*r,e,(V*X).sum(axis=(1,2)),X.reshape(-1,6)])
    A=np.vstack([block(-.35)[:0:-1],block(.35)])
    assert np.max(abs(A[:,3]))<1e-10 and np.argmin(A[:,1])==200
    assert A[201,2]<A[200,2]<A[199,2]
    print('Max energy residual',max(abs(A[:,3])),'shape at t=-.1,0,+.1 (interpolated)',np.interp([-.1,0,.1],A[:,0],A[:,2]))
    np.savetxt('three-body.csv',A,delimiter=',',header='time,sqrt_I,shape,energy,D,x1,y1,x2,y2,x3,y3',comments='')
def identities():
    t,q=sy.symbols('t q',real=True)
    y=(1+q*sy.cosh(2*t))/2
    assert sy.simplify(sy.diff(y,t)**2-4*(y*y-y+(1-q*q)/4))==0
    assert sy.simplify(sy.diff(y,t,2)-4*y+2)==0
    x,r,c=sy.symbols('x r c',positive=True)
    for n in [3,4]:
        u=c/(x**n+r**n)
        material=c*x**n/(x**n+r**n)**2
        pressure=-u+sy.Rational(n,3)*material
        assert sy.simplify(x*sy.diff(u,x)+3*(u+pressure))==0
        assert sy.simplify(sy.diff(pressure,x)/sy.diff(u,x)+1-sy.Rational(n,3)*(1-2*r**n/(x**n+r**n)))==0
    print('PASS closed radiation solution, conservation and pressure derivatives.')
def scan():
    mp.mp.dps=70
    err=0
    for k,r,x,N,dot,f,s,fmax,smax,cm,cr in np.loadtxt('solutions.csv',delimiter=',',skiprows=1):
        assert dot>0 and f<fmax and s<smax and cm<0 and cr<0
        assert abs(F(1,k,r)-k-1)<2e-15
        a,b=mp.mpf(str(k)),mp.mpf(str(r))
        # Direct bisection on the density, independent of log-space root finding.
        def check(x):
            return x*x*(1+a+sum(o*(1+b**n)*(1-x**n)/(x**n+b**n) for n,o in [(3,mp.mpf('.315')),(4,mp.mpf('.000092'))]))-a
        lo,hi=mp.mpf(0),b
        for _ in range(130):
            mid=(lo+hi)/2
            if check(mid)>0:hi=mid
            else:lo=mid
        err=max(err,abs(float((lo+hi)/2)/x-1))
    assert err<1e-12
    print('PASS all 486 roots, caps, normalization and signs. Largest relative root discrepancy',err)
if __name__=='__main__':
    mechanics()
    identities()
    scan()
