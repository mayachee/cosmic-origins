"""Energy-conserving homogeneous extension of quantum_cycle, not a microscopic decay law."""
from math import pi, sqrt
import numpy as np
from scipy.integrate import solve_ivp
from oscillations import K,W,potential
from quantum_cycle import evolve

F = potential(0)[0]
H0 = sqrt(F/3)
MU,L = .76,1000.
C = 1/(2*pi**2*L**2)


def components(y):
    a,H,z,v,x,b,u,d,V,r = y
    atom = (b*b+d*d+(1+(MU*a)**2)*(x*x+u*u))*.5
    q = C*atom/a**4
    pq = (q-C*MU**2*(x*x+u*u)/a**2)/3
    scalar = .5*v*v+potential(z)[0]-F
    stiff = K/a**6
    total = V+r+scalar+stiff+q
    return total,q,pq,scalar,stiff


def run(y0,rule,limit,atol=2e-13):
    def rhs(t,y):
        a,H,z,v,x,b,u,d,V,r = y
        _,grad,_,G = potential(z)
        _,q,pq,_,stiff = components(y)
        rate = {'off':0.,'damping':0.,'fast':8*H,'slow':3*H,
                'constant':4*H0}[rule]
        drag = H0 if rule=='damping' else 0.
        source = rate*V
        freq = 1/a+MU**2*a
        return [a*H,1/a**2-.5*(v*v+2*stiff+q+pq+4*r/3),
                -W*v/(2*G),-(3*H+drag)*v-grad,
                b/a,-freq*x,d/a,-freq*u,-source,-4*H*r+source+drag*v*v]

    def size(t,y):
        return y[0]-limit
    def turn(t,y):
        return y[1]
    def half(t,y):
        return y[9]-.5*components(y)[0]
    def peak(t,y):
        return rhs(t,y)[9]
    size.terminal = turn.terminal = True
    turn.direction = peak.direction = -1
    half.direction = 1
    # Enforce the expanding Friedmann branch on entry (remove roundoff drift).
    y0=y0.copy()
    y0[1]=sqrt(components(y0)[0]/3-1/y0[0]**2)
    sol = solve_ivp(rhs,(0,5000),y0,method='DOP853',rtol=100*atol,atol=atol,
                    events=(size,turn,half,peak),max_step=.25)
    if sol.status!=1:
        raise RuntimeError(sol.message)
    return sol


def test(start,rule,extent=10,atol=2e-13):
    a0 = start[0]
    sol = run(start,rule,a0*extent,atol)
    f = np.array([y[9]/components(y)[0] for y in sol.y.T])
    err = max(abs(3*(y[1]**2+1/y[0]**2)-components(y)[0])/
              components(y)[0] for y in sol.y.T)
    pos = 'turn' if len(sol.t_events[1]) else 'limit'
    half = sol.y_events[2]
    peak = sol.y_events[3]
    print(f'{a0:.6g} {rule}: half x={half[0,0]/a0 if len(half) else None}, '
          f'peak rho={peak[0,9] if len(peak) else None}, '
          f'max fraction={f.max():.8f}, {pos} a={sol.y[0,-1]:.7f}, '
          f'end fraction={f[-1]:.8f}, max relative constraint={err:.2g}',flush=True)
    if rule=='fast':
        x = sol.y[0]/a0
        analytic = 2*F*(x**-4-x**-8)
        assert np.max(np.abs(analytic-sol.y[9]))<1e-8
    assert err<1e-5
    return sol


def initial():
    _,s = evolve(mu=MU,L=L,tol=2e-12)
    assert s.status==1
    y = np.r_[s.y[:,-1], F,0.]
    print('At entry: a, H, z, v',y[:4], 'total, q, pq, excess phi, stiff',components(y))
    assert abs(y[2])<1 and components(y)[0]<2*F
    return y


def delayed(entry,prior=65,after=45,tol=1e-11):
    """Rescale decaying amplitudes so small residual energies remain resolved."""
    a0,_,z,v,x,b,u,d = entry[:8]
    # State uses N=log(a/a0), Z,V=a^(3/2)*(z,v) and
    # X,Y=sqrt(a)*(Re,Im)u, B,D=(Re,Im)u_prime/sqrt(a).
    ic = [0.,a0**1.5*z,a0**1.5*v,sqrt(a0)*x,b/sqrt(a0),
          sqrt(a0)*u,d/sqrt(a0)]
    def energy(y):
        N,Z,V,X,B,Y,D = y
        a = a0*np.exp(N)
        z=Z/a**1.5
        g=1.3-.3*z*z
        # Exact difference V(z)-V(0), avoiding catastrophic cancellation.
        excess=.5*V*V/a**3+.3*z*z/(1.3*g)*(31.05-12.04*(1/g+1/1.3))
        q=.5*C*(B*B+D*D+(MU**2+a**-2)*(X*X+Y*Y))/a**3
        H=sqrt((F+excess+q+K/a**6)/3-a**-2)
        return a,H,excess,q
    def rhs(t,y):
        N,Z,V,X,B,Y,D = y
        a,H,_,_=energy(y)
        _,grad,_,G=potential(Z/a**1.5)
        om=MU**2+a**-2
        return [H,1.5*H*Z-W*V/(2*G),-1.5*H*V-a**1.5*grad,
                B+.5*H*X,-om*X-.5*H*B,D+.5*H*Y,-om*Y-.5*H*D]
    def ready(t,y):
        return y[0]-prior
    ready.terminal=True
    sol=solve_ivp(rhs,(0,5*prior+10),ic,method="DOP853",events=ready,
                  rtol=tol,atol=tol*.001,max_step=.25)
    assert sol.status==1
    A,H,excess,q=energy(sol.y[:,-1])
    other=excess+q+K/A**6
    X=np.exp(after)
    # For 2<=x<=X the inverse fraction is at most
    # 1+1/30+other/radiation(X). Other components cannot grow in expansion.
    bound=1/(1+1/30+other/(2*F*(X**-4-X**-8)))
    margin=F*A**2/3*min(1.,2*X**-2-X**-6)
    assert margin>1 and bound>.96
    print('delay, horizon, excess, oscillator, curvature margin, fraction bound',
          prior,after,excess,q,margin,bound)
    return A,other


if __name__=='__main__':
    y = initial()
    test(y,'damping')
    for a in (5,10,100):
        start = run(y,'off',a).y[:,-1]
        print('before decay',a,components(start))
        test(start,'fast')
        if a==10:
            test(start,'fast',atol=1e-14)
            test(start,'constant')
            test(start,'slow')
    delayed(y)
    delayed(y,tol=1e-12)
