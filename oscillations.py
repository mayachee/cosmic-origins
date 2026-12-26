"""Alternative oscillating-field model. Run with Python 3, NumPy and SciPy."""
import math
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

E, K = .15, .19
W = math.sqrt((1-K)/E)
P = 2*math.pi/W
MOM = math.sqrt(2*K)


def potential(z):
    """Parametric V, dV/dphi, d2V/dphi2 and G. dphi/dz = -2G/W."""
    b = 1+2*E*(1-z*z)
    if b <= 0:
        raise ValueError("Outside the chosen extension of the potential")
    m = (1-K)*(1+E)
    dm = ddm = 0.
    for j in range(1,5):
        term = K*E/b**j
        m += term
        dm -= j*term/b
        ddm += j*(j+1)*term/b**2
    G = 2*math.sqrt(m)/b
    l = dm/(2*m)-1/b
    g2 = l*l+.5*(ddm/m-(dm/m)**2)+1/b**2
    J = .5+(b-1)*(l+3/b)
    Jp = 1.5*l+3/b+(b-1)*(g2+3*(l-1/b)/b)
    h2 = 4*E*E*W*W*(1-z*z)*z*z/b**2
    D = E*W*W*((1+E)*(2*z*z-1)-E)/b**2
    return 3*h2+2/b**2+D, -W*z*G*J, W*W*(.5*J-2*E*z*z*Jp), G


def background(t):
    x = W*t
    s, z = math.sin(x/2), math.cos(x/2)
    a = 1+2*E*s*s
    H = 2*E*W*s*z/a
    V, grad, mass, G = potential(z)
    return a,H,s*G,MOM/a**3,grad,mass


def flow(rhs, initial, tol, duration=P):
    shape = initial.shape
    result = solve_ivp(lambda t,y: rhs(t,y.reshape(shape)).ravel(),
                       (0,duration),initial.ravel(),method="DOP853",
                       rtol=tol,atol=tol*.01)
    if not result.success:
        raise ArithmeticError(result.message)
    return result.y[:,-1].reshape(shape)


def uniform(tol,twice=False):
    """H=0 section. Fix free-field momentum and quotient its constant shift."""
    def rhs(t,y):
        a,H,v,w,U,B = background(t)
        q,h,f,d = y
        return np.array([h,(3*w*w-2/a**2)*q-v*d,d,-3*H*d-3*v*h-B*f])
    u = -potential(1)[1]
    y = np.array([[u/(6*(1-K)),0],[0,0],[1,0],[0,1]])
    if twice:
        q,h,f,d = flow(rhs,y,tol,2*P)
        return np.array([f,d-u*h/(1-K)])
    q,h,f,d = flow(rhs,y,tol)
    # Correct the crossing time, then reflect phi at alternate bounces.
    return -np.array([f,d+u*h/(1-K)])


def dipole(tol):
    def rhs(t,y):
        a,H,v,w,U,B = background(t)
        L = v*v+w*w
        damp = 3*H+2*v*U/L
        freq = 3/a**2+B+2*U*(U+3*H*v)/L
        return np.array([y[1],-freq*y[0]-damp*y[1]])
    return -flow(rhs,np.eye(2),tol)


def modes(nmax,tol,twice=False):
    ns = np.arange(2,nmax+1)[:,None]
    def rhs(t,y):
        a,H,v,w,U,B = background(t)
        p = ns*(ns+2)/a**2
        f,d,g,b = y[:,:,:4].transpose(1,0,2)
        psi = -.5*(v*d+w*b+(U+3*H*v)*f+3*H*w*g)/(p-3/a**2-.5*(v*v+w*w))
        dpsi = .5*(v*f+w*g)-H*psi
        out = np.empty_like(y)
        out[:,0,:4] = d
        out[:,1,:4] = -(p+B)*f-3*H*d+4*v*dpsi-2*U*psi
        out[:,2,:4] = b
        out[:,3,:4] = -p*g-3*H*b+4*w*dpsi
        out[:,0,4:] = y[:,1,4:]
        out[:,1,4:] = -p*y[:,0,4:]-3*H*y[:,1,4:]
        out[:,2:,4:] = 0
        return out
    y = np.zeros((nmax-1,4,6))
    y[:,:,:4] = np.eye(4)
    y[:,:2,4:] = np.eye(2)
    end = flow(rhs,y,tol,2*P if twice else P)
    if not twice:
        end[:,:2,:4] *= -1
    return end[:,:,:4],end[:,:2,4:]


def report(matrices,label):
    if matrices.ndim == 2:
        matrices = matrices[None,:,:]
    eig = np.linalg.eigvals(matrices)
    error = np.abs(np.abs(eig)-1)
    separation = np.abs(eig[:,:,None]-eig[:,None,:])+10*np.eye(eig.shape[1])
    print(label,"max modulus error %.3g, min pair distance %.6g" %
          (error.max(),separation.min()))
    if error.max()>1e-7 or separation.min()<1e-6:
        print('Inspect',np.where((error.max(axis=1)>1e-7) |
                                  (separation.min(axis=(1,2))<1e-6))[0]+2)
    return error.max()


def linear(nmax,tol):
    print('nmax',nmax,'rtol',tol)
    for label,M in [('uniform',uniform(tol)),('dipole',dipole(tol))]:
        print(label,'trace',np.trace(M),'det',np.linalg.det(M))
        report(M,label)
    s,t = modes(nmax,tol)
    report(s,'scalar')
    report(t,'tensor')
    if tol < 1e-11:
        S,T = modes(nmax,tol,True)
        M = uniform(tol)
        errors = [np.max(np.abs(S-s@s)),np.max(np.abs(T-t@t)),
                  np.max(np.abs(uniform(tol,True)-M@M))]
        print('Two-period composition errors (scalar,tensor,uniform)',errors)
        if max(errors)>1e-7:
            raise ArithmeticError('Two-period check failed')


def nonlinear(dv,cycles,tol):
    """Uniform perturbation at fixed momentum, v(0)=dv. Keep Friedmann constraint."""
    def residual(a):
        return 3/a**2-K/a**6-.5*dv**2-potential(1)[0]
    a0 = brentq(residual,.95,1.05,xtol=1e-15)
    def rhs(t,y):
        a,H,z,v = y
        V,U,B,G = potential(z)
        return [a*H,1/a**2-.5*v*v-K/a**6,-W*v/(2*G),-3*H*v-U]
    def minimum(t,y):
        return y[1]
    minimum.direction = 1
    result = solve_ivp(rhs,(0,(cycles+.5)*P),[a0,0,1,dv],method='DOP853',
                       events=minimum,rtol=tol,atol=tol*.01,max_step=P/20)
    if not result.success:
        raise ArithmeticError(result.message)
    radii = result.y_events[0][:,0]
    print('Final a,H,z,v',result.y[:,-1])
    # Sufficient condition for expansion to continue on the inner potential branch.
    for t,(a,H,z,v) in zip(result.t,result.y.T):
        if (H>0 and abs(z)<1 and 3/a**2<potential(0)[0] and
            .5*v*v+potential(z)[0]<potential(1)[0]):
            print('Expansion trap by time t/P = %.5f' % (t/P))
            break
    errors = [abs(3*(H*H+a**-2)-K/a**6-.5*v*v-potential(z)[0])
              for a,H,z,v in result.y.T]
    print('dv',dv,'cycles observed',len(radii)-1,'bounce radii',min(radii),
          max(radii),'max constraint residual',max(errors))
    return result


if __name__ == '__main__':
    print('Geometric period',P)
    for tol in [2e-10,2e-12]:
        linear(64,tol)
    for dv in (0.,.001,-.001,.002,.003,.005):
        nonlinear(dv,100,2e-12)
