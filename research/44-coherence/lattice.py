"""Test the local roll approximation on a subset, retaining spatial gradients."""
from domains import *
from scipy.sparse import csr_matrix
def check(label,delay,seed,count=24,step=.04):
    radius=R*np.exp(delay)
    xyz=sites(8)
    k,w,sigma=power()
    radii=radius*np.sqrt(np.arange(257))/8
    corr=np.sinc(np.outer(radii,k)/pi)@w
    d=np.rint(cdist(xyz,xyz,'sqeuclidean')).astype(np.int32)
    C=corr[d]
    C.flat[::len(C)+1]+=1.e-12
    # Same random draws as the beginning of each sample in domains.py.
    vals=np.linalg.cholesky(C)@np.random.default_rng(seed).standard_normal((len(C),256))[:,:count]
    reference=np.loadtxt(out/(label+'.csv'),delimiter=',',skiprows=1)[:count,0]
    assert np.array_equal(reference,(vals>0).mean(axis=0))
    # Adjacent sites only. Omitted links at boundary impose a no-flux condition.
    links=csr_matrix((d==1).astype(float))
    degree=np.array(links.sum(axis=1))
    def rhs(t,q,v):
        lap=(links@q-degree*q)*(8/radius)**2
        return -3*v+2*kappa/H**2*np.sin(q)*(np.cos(q)-z)+np.exp(-2*t)*lap
    t=8.
    q=vals*sigma*exp(t*alpha)/F
    v=q*alpha
    count_steps=round((23.-t)/step)
    for i in range(count_steps):
        h=step
        a1=rhs(t,q,v)
        v2=v+h*a1/2
        a2=rhs(t+h/2,q+h*v/2,v2)
        v3=v+h*a2/2
        a3=rhs(t+h/2,q+h*v2/2,v3)
        v4=v+h*a3
        a4=rhs(t+h,q+h*v3,v4)
        q=q+h*(v+2*v2+2*v3+v4)/6
        v=v+h*(a1+2*a2+2*a3+a4)/6
        t+=h
    ref=np.sign(vals)
    final=np.sign(q)
    print(label,step,count,'grids, sites, changed signs, changed classifications, max angle residual',
          q.size,np.sum(final!=ref),np.sum((np.abs(ref.mean(0))==1)!=(np.abs(final.mean(0))==1)),
          abs(abs(q)-th).max(),flush=True)
if __name__=='__main__':
    for label,delay,seed in [('base',0,44001),('delay2',2,44006)]:
        check(label,delay,seed)
        check(label,delay,seed,count=6,step=.02)
