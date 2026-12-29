"""Same finite Gaussian samples as Step 44. Add a homogeneous seed offset."""
from domains import *
from scipy.special import ndtr
beta=alpha+3
factor=12*F/(alpha*(alpha+beta))
def critical(label,delay,seed,trials):
    k,w,sigma=power()
    xyz=sites(8)
    r=R*exp(delay)
    d=np.rint(cdist(xyz,xyz,'sqeuclidean')).astype(np.int32)
    corr=np.sinc(np.outer(r*np.sqrt(np.arange(257))/8,k)/pi)@w
    C=corr[d]
    C.flat[::len(xyz)+1]+=1.e-12
    L=np.linalg.cholesky(C)
    rng=np.random.default_rng(seed)
    vals=[]
    for i in range(0,trials,256):
        v=L@rng.standard_normal((len(xyz),256))
        vals.append([v.min(axis=0),v.max(axis=0),v[len(v)//2]])
    small,large,mid=np.hstack(vals)
    np.savetxt(out/(label+'-extrema.csv'),np.stack([small,large,mid],axis=1),delimiter=',',comments='',header='minimum_sigma,maximum_sigma,center_sigma')
    print(label,'trials, radius, seed sigma, xi per sigma',trials,r,sigma,sigma/factor)
    print('Empirical xi for 50, 90, 95, 99% positive on grid',*np.quantile(-small*sigma/factor,[.5,.9,.95,.99]))
    rows=[]
    for xi in np.unique(np.r_[np.arange(-200,201)*1.e-19,[-2e-17,-1e-17,-5e-18,0.,5e-18,1e-17,2e-17]]):
        q=xi*factor/sigma
        pos=(small+q>0).sum()
        neg=(large+q<0).sum()
        mixed=trials-pos-neg
        central=(mid+q>0).mean()
        assert abs(central-ndtr(q))<.04
        rows.append([xi,q,pos,neg,mixed,central,ndtr(q),2*ndtr(q)-1])
        if xi in [0.,5e-18,1e-17,2e-17,-1e-17]:
            print('xi, sigma shift, positive, negative, mixed, simulated & expected center, expected signed fraction',*rows[-1])
    np.savetxt(out/(label+'-scan.csv'),rows,delimiter=',',comments='',header='xi,shift_sigma,positive,negative,mixed,center_MC,center_prediction,expected_signed_fraction')
    return np.array(rows)
if __name__=='__main__':
    print('alpha, beta, GeV per xi',alpha,beta,factor)
    for label,delay,seed,n in [('base',0,44001,8192),('delay1',1,44005,4096),('delay2',2,44006,4096)]:
        critical(label,delay,seed,n)
