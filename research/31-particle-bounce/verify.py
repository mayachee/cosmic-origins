"""Cross-checks for the geometry, mode evolution, symmetry, convergence and small coupling."""
from production import *
import sympy as sp
def geometry():
    t,s=sp.symbols('t s',positive=True)
    a=sp.sqrt(1+s*s*t*t)
    h=sp.diff(a,t)/a
    K=1+h*h-sp.diff(h,t)
    V=2+2*h*h+sp.diff(h,t)
    assert sp.simplify(K+V-3*(1+h*h))==0
    assert sp.simplify(sp.diff((K+V)/a**2,t)+6*h*K/a**2)==0
    assert sp.simplify(K-(1-s**2+s**2*t**2*(2+2*s**2)+s**4*t**4)/(1+s**2*t**2)**2)==0
    print('PASS. Friedmann, positive scalar kinetic term for 0<s<1, continuity.')
def compare():
    raw=np.loadtxt('scan.csv',delimiter=',',skiprows=1)
    e=np.max(abs(raw[:,6]-raw[:,7]))
    assert e<1e-7 and np.max(raw[:,10])<1e-7
    print('45 runs. Largest charge mismatch',e,'largest canonical norm residual',np.max(raw[:,10]))
    r=raw.reshape(5,9,-1)
    assert np.max(abs(r[:,:,2:6]-r[:,::-1,[3,2,5,4]]))<1e-8
    assert np.max(abs(r[:,4,6:8]))<1e-9
    print('PASS. Swapping phase sign exchanges particles and antiparticles. Static phase gives zero net charge.')
    # Weber equation test for each species with coupling zero
    n=np.arange(1,51)
    exact=(n**2)@np.exp(-np.pi*(n[:,None]**2+MU**2)/(S*MU))
    free=solve(0,0,N=10,end=20,rtol=8e-12)[0][[2,4]]
    print('Weber limits',exact,'at cutoff 20',free,'relative discrepancy',free/exact-1)
    assert np.max(abs(free/exact-1))<.0001
    # Gaussian Fourier limit at s=0
    for om in [-4,4]:
        g=.002
        v=solve(g,om,N=8,end=9,s=0.,rtol=1e-11)[0]
        w1,w2=np.sqrt(n[:,None]**2+MU**2).T
        coeff=np.pi*T*T*g*g/(2*w1*w2)
        Q=(n*n)@(coeff*(np.exp(-T*T*(w1+w2-om)**2)-np.exp(-T*T*(w1+w2+om)**2)))
        print('Weak static limit, omega',om,'numerical / analytic',v[6]/Q)
        assert abs(v[6]/Q-1)<1e-5
    base=r[3,6]
    out=[]
    for N,end,rt in [(10,8,3e-10),(16,10,2e-10),(20,12,2e-11),(24,16,1e-11)]:
        row,tab,h=solve(N=N,end=end,rtol=rt,history=True)
        out.append([N,end,rt,*row[2:9],h[200,-1],np.max(h[:,-1]),row[10]])
        print('N, endpoint, Q, entropy, mid-bounce ratio, sample max',N,end,row[6],row[8],h[200,-1],np.max(h[:,-1]))
    np.savetxt('convergence.csv',out,delimiter=',',header='mode_cutoff,eta_endpoint,rtol,V,Vbar,D,Dbar,QV,QD,entropy,bounce_ratio,peak_sampled_ratio,norm_error',comments='')
    assert max(abs(np.array(out[-1][3:9])-base[2:8]))<1e-5
    assert abs(out[-1][9]-base[8])<1e-5
    assert np.max(abs(raw[:,15]-raw[:,6]))<1e-7
    assert np.max(abs(raw[:,12:15].sum(axis=1)-1.))<1e-10
    assert np.max(abs(r[:,:,12]-r[:,::-1,14]))<1e-7
    assert np.min(raw[:,13]-raw[:,11])>-1e-9
    print("Probability check, max discrepancy of charge from moments and counting",np.max(abs(raw[:,15]-raw[:,6])))
    print('PASS. Full integration checks.')
if __name__=='__main__':
    geometry()
    compare()
