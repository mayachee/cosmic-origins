"""Test one active triplet with bosonic ladder matrix elements. Constant geometry step."""
from model import *
from collections import defaultdict
def distributions(kind,sign,N):
    # Per mode, half vacuum. In the geometric case P(n)=2^(-1-n).
    # The sign of a triplet is the parity of the number of occupied modes.
    z=defaultdict(float);up=0.;mass=0.
    for n in product(range((2 if kind=='binary' else N+1)),repeat=3):
        odd=(-1)**sum(i>0 for i in n)
        w=(1+sign*odd)*(.125 if kind=='binary' else 2.**(-sum(n)-3))
        if not w:continue
        mass+=w
        z[(1+n[0])*(1+n[1])*(1+n[2])]+=w
        if min(n)>0:
            up+=w;z[n[0]*n[1]*n[2]]-=w
    return z,up,mass
def bosons(times,kind,sign,N=36):
    z,up,mass=distributions(kind,sign,N)
    assert 1-mass<4*2.**(-N)
    # Each m=1,n state couples only to m=0,n+(1,1,1).
    a=np.array(list(z.keys()));w=np.array(list(z.values()))
    P=.5+.5*(np.sin(np.outer(times,np.sqrt(a)))**2@w)
    return P,.5+(mass-up)/4
def run():
    rows=[];grid=np.linspace(-1,1,401);t=grid*np.pi
    for kind in ['binary','geometric']:
        for sign in (1,0,-1):
            p,avg=bosons(t,kind,sign)
            assert np.max(abs(p-p[::-1]))<1e-11
            assert abs(avg-(.5+(1-(1-sign)/8)/4))<1e-9
            print(kind,sign,'half',p[300], 'avg',avg, '9 votes at half',vote(p[300]))
            for v,u in zip(grid,p):
                rows.append(dict(initial=kind,parity=sign,time_over_pi=v,zero=u,majority_9=vote(u),mean_zero=avg))
    save('bosons.csv',rows)
if __name__=='__main__':run()
