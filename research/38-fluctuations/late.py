"""Bound uniformity if unbiased diffusion continues until the end of inflation."""
from choice import *
from scipy.optimize import minimize_scalar
from scipy.special import log_ndtr
dt=log(2)
v=shared+2*dt
w=Nexit-2*dt
def upper(a):
    # One last independent noise path in each of 512 third-generation cells.
    # Either at least one of the 64 second-generation ancestors exceeds a,
    # or each of those 512 paths has success probability no higher than Phi(a/sqrt(w)).
    return 2*(64*ndtr(-a/sqrt(v))+exp(512*log_ndtr(a/sqrt(w))))
def selected(dx,L):
    x=dx*np.arange(-round(L/dx),round(L/dx)+1)
    weights=np.exp(-x*x/(2*shared))
    weights/=sum(weights)
    p=ndtr(x/sqrt(w))**8
    pad=round(12*sqrt(dt)/dx)
    y=dx*np.arange(-pad,pad+1)
    G=np.exp(-y*y/(2*dt))
    G/=G.sum()
    for i in range(2):
        p=np.convolve(np.pad(p,pad,mode='edge'),G,mode='valid')**8
    return 2*(p@weights)
if __name__=='__main__':
    opt=minimize_scalar(upper,bounds=(0,30),method='bounded')
    print('Ancestor variance, independent tail variance',v,w)
    print('Optimal a and bound',opt.x,opt.fun)
    for a in [12,13,14,15,16]:
        print('a, either-side union bound',a,upper(a))
    p=selected(.01,30)
    p2=selected(.005,36)
    print('512 prescribed paths uniform (either sign):',p,p2)
    assert 0<p<opt.fun and abs(p/p2-1)<1e-6
    print('PASS. These are upper bounds on uniformity in a late diffusion model only.')
