"""Nonlinear homogeneous growth, energy budget and reheating checks."""
from domains import *
from scipy.integrate import solve_ivp, quad
from scipy.special import jv, yv
from scipy.optimize import brentq
import symmetry as sy
from mpmath import mp
start=8.
bar=kappa*(1-z)**2
def energy(x,v):
    return .5*H**2*v**2+kappa*(np.cos(x)-z)**2
def curve(n=1001):
    # Solve one autonomous growing trajectory and translate in time.
    eps=1e-11
    def eq(t,y):
        q,v=y
        return [v,-3*v+2*kappa/H**2*sin(q)*(cos(q)-z)]
    sol=solve_ivp(eq,(0,44),(eps,alpha*eps),method='DOP853',rtol=1e-11,atol=1e-16,dense_output=True,max_step=.04)
    assert sol.success
    def get(amp,N):
        t=N+np.log(abs(amp)/F/eps)/alpha
        return np.sign(amp)*sol.sol(t)
    amps=power()[2]*np.array([.01,1.,3.])
    N=np.linspace(8,Ne,n)
    rows=[N]
    for amp in amps:
        q,v=get(amp,N)
        rows.append(q)
        assert np.max(np.diff(energy(q,v)))<1.e-12
        tmark=brentq(lambda time:get(amp,time)[0]-.9*th,8.,19.)
        print('Seed in sigma, first 90% N, final angular residual',amp/amps[1],tmark,q[-1]-th)
    np.savetxt(out/'roll.csv',np.stack(rows,axis=1),delimiter=',',comments='',header='N,theta_seed_0.01,theta_seed_1,theta_seed_3')
    return get
def checks():
    print('Barrier/F^2 GeV^2 and barrier fraction of background',bar,bar*F**2/bg.rhoi)
    print('hill slope alpha, end, handoff',alpha,Ne,start)
    # Compare growing coefficient to exact equation solution with oscillatory start.
    for k in [1.,3.,10.,50.,250.]:
        w=np.hypot(k,1.)
        u=k*np.sqrt(k/w)
        def linear(n,y):
            return y[1],-3*y[1]+(top2/H**2-k*k*np.exp(-2*n))*y[0]
        s=solve_ivp(linear,[0,13],[u+0j,(-1-1j*w)*u],method='DOP853',rtol=1e-11,atol=1.e-13,dense_output=True)
        err=abs(s.y[0,-1]/(exp(13*alpha)*grow(k))-1)
        print('Mode, error versus exact integration at N=13',k,err)
        assert err<1.e-6
    k,w,sigma=power()
    print('RMS wave number, gradient to hill force scale at handoff',sqrt(w@k**2),sqrt(w@k**4)*exp(-2*start)*H**2/top2)
    # Exact finite-time solution (the decaying mode is retained here).
    freq=np.hypot(k,1.)
    u=k*np.sqrt(k/freq)
    c=-pi/2*u*((.5-1j*freq)*jv(nu,k)+k*jvp(nu,k))
    from scipy.special import yvp
    d=pi/2*u*((.5-1j*freq)*yv(nu,k)+k*yvp(nu,k))
    r=k*np.exp(-start)
    exact=np.exp(-nu*start)*(d*jv(nu,r)+c*yv(nu,r))
    print('RMS fractional field correction at handoff',sqrt(w@abs(exact/grow(k)-1)**2))
    get=curve()
    for a in np.genfromtxt(out/'survey.csv',delimiter=',',names=True,dtype=None,encoding='utf8'):
        smax=a['sigma_GeV']*a['max_abs']*exp(alpha*start)/F
        assert energy(smax,alpha*smax)<bar
        amps=a['sigma_GeV']*np.geomspace(a['min_abs'],a['max_abs'],1001)
        q,v=get(amps,Ne-a['delay'])
        print('Tested range',a['label'],'max initial angle, maximum sampled residual energy/barrier',smax,max(energy(q,v))/bar)
        assert max(energy(q,v))/bar<1e-22
    # Nonthermal parent population modeled as nonrelativistic, at fixed number.
    def mass(ang):
        B=sy.matrix(ang,X)
        return mp.sqrt(mp.eighe(B.H*B,eigvals_only=True)[0])*sy.D
    m0=mass(0)
    dm=mass(mp.pi/2)-m0
    # Upper bound permits the full mass excursion and assumes no dilution initially.
    q=float(dm/m0)*bg.rhoi/(bar*F**2)
    print('Parent mass span GeV, relative span and maximal additional energy/barrier',float(dm),float(dm/m0),q)
    assert q>0 and q<1e-10
    budget=q+1e-22
    left=np.arccos(z+(1-z)*sqrt(budget))
    right=np.arccos(z-(1-z)*sqrt(budget))
    print('Positive well interval in radians from energy bound',left,right)
    samples=np.array([sy.source(t,X)[0] for t in np.linspace(left,right,21)])
    print('Sample source ratios at extremes of response',samples.min(),samples.max())
    # A sufficient condition for retaining a sign with an extra positive bath term.
    gamma,Tpeak=bg.evolve()[[1,2]]
    print('Gamma, Tpeak, equilibrium hill restoration coefficient, conservative survival coefficient',gamma,Tpeak,top2/Tpeak**2,bar*(1-budget)/(2*(1-z)*Tpeak**2))
    print('Integrated exponential decay weight through u=50',quad(lambda u:exp(-u),0,50)[0])
    print('Idealized decay-weighted net baryons and dark charge on positive branch',bg.YB,-bg.YB/bg.c)
    print('PASS')
if __name__=='__main__':checks()
