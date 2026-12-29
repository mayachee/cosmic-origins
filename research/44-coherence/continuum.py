"""Kac-Rice bound for the continuous, smooth Gaussian growing coefficient."""
from domains import *
from scipy.integrate import quad
def bound(delay=0.,high=256,n=8193):
    k,w,_=power(high=high,n=n)
    r=R*exp(delay)
    s=sqrt(w@k**2/3)
    h=w@k**4/5
    interior=4*pi*r**3/3*(h-s**4+h/3)/(2*pi*pi*s)
    def boundary_term(t):
        # Evaluate tau*sin(t) directly, avoiding polar singularities.
        v=sqrt((h-s**4)*sin(t)**2+(s/r)**2)
        c=-s*cos(t)/(r*v)
        return v*(sqrt(max(0.,1-c*c))+c*np.arcsin(c))
    boundary=2*r*r/pi*quad(boundary_term,0,pi,epsabs=1e-12)[0]
    lower=max(0.,1-(interior+boundary)/2)
    pair=1-np.arccos(w@np.sinc(2*r*k/pi))/pi
    return s,h,interior,boundary,lower,pair
if __name__=='__main__':
    for lag in [0,1,2]:
        for high in [128,256,512]:
            ans=bound(lag,high)
            print('delay, Kmax, s, h, interior bound, boundary mean, lower & upper',lag,high,*ans)
            assert np.max(np.abs(np.array(ans)-bound(lag,high,32769))/(1+np.array(ans)))<1e-5
