"""Real covariance check independent of the complex Bogoliubov implementation.
Use a different integrator for four real fields per harmonic."""
import numpy as np
from scipy.integrate import solve_ivp
def reference(n,rate):
    def vacuum(t):
        mass2=np.array([1.,1.,4.,4.])
        k=n*n+mass2
        b=mass2*.25
        w=np.sqrt(k+b*t*t)
        dw=b*t/w
        diff=-b/4/w**3+5/8*b**2*t**2/w**5
        dd=3*b*dw/4/w**4+5*b**2*t/4/w**5-25*b**2*t*t*dw/8/w**6
        W=w+diff
        u=-(dw+dd)/2/W
        A=np.diag(1/(2*W))
        return np.block([[A,A*u],[A*u,A*(W**2+u**2)]])
    def rhs(t,y):
        amp=np.exp(-t*t/1.28)
        a=amp*np.cos(rate*t)
        b=-amp*np.sin(rate*t)
        P=np.diag(n*n+(1+.25*t*t)*np.array([1.,1.,4.,4.]))
        P[:2,2:]=P[2:,:2]=[[a,b],[b,-a]]
        M=y.reshape(8,8)
        V=np.vstack([M[4:],-P@M[:4]])
        return (V+V.T).ravel()
    sol=solve_ivp(rhs,(-10.,10.),vacuum(-10.).ravel(),method='LSODA',rtol=3e-11,atol=2e-13)
    assert sol.success
    m=sol.y[:,-1].reshape(8,8)
    return m[1,4]-m[0,5],m[3,6]-m[2,7]
if __name__=='__main__':
    data=np.loadtxt('modes.csv',delimiter=',',skiprows=1)
    errs=[]
    for rate in [-4,0,4]:
        for n in range(1,5):
            row=data[(data[:,0]==1)&(data[:,1]==rate)&(data[:,2]==n)][0]
            errs.extend(abs(np.array(reference(n,rate))-(row[[4,6]]-row[[5,7]])))
    print('Independent real field covariance ODE. Maximum absolute charge discrepancy',max(errs))
    assert max(errs)<1e-7
