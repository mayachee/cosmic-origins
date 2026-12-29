from records import *
from math import comb
from scipy.signal import convolve
from dynamics import persistence
def full(N,r):
    k=np.array([i.bit_count() for i in range(2**N)])
    H=np.diag(-.5*(N-2*k)**2/N)
    for j in range(N): H[np.arange(2**N),np.arange(2**N)^(1<<j)]=-.5
    w,U=np.linalg.eigh(H)
    v=U[:,0]
    # rows index the retained sites and columns the r traced sites
    A=np.where(2*k<N,v,0).reshape(-1,2**r)
    A/=np.linalg.norm(A)
    B=A[::-1,::-1]
    exact=np.linalg.svd(A@B.T,compute_uv=False).sum()
    R=readout(N,.5,1.,r,True)
    assert abs(exact-R['site_coherence'])<1e-7
    return abs(exact-R['site_coherence'])
def channel_check(r):
    a=contrast();e=(1-a)/2;T=channel(r,a)
    err=0
    for i in [0,r//4,r//2,r]:
        expected=convolve(binom.pmf(np.arange(i+1),i,1-e),binom.pmf(np.arange(r-i+1),r-i,e),method='direct')
        err=max(err,max(abs(expected-T[i])))
    return err
if __name__=='__main__':
    print('max full partial trace error',max(full(n,r) for n in [5,7,9] for r in [1,3,5]))
    print('maximum channel element error',max(channel_check(r) for r in [1,3,11,151,601,1001]))
    for J,h in [(0,1.),(1,.5)]:
        for r in [7,351,601]:
            k,w,H=split(65535,h,J,r)
            e=(1-contrast())/2
            # Convolution CDF using the binomial survival function.
            j=np.arange(r+1)[:,None];l=np.arange(r+1)[None,:]
            chance=(binom.pmf(l,j,1-e)*binom.sf(r//2-l,r-j,e)).sum(axis=1)
            alt=w@(H@chance)
            ans=readout(65535,h,J,r)
            print(J,r,alt,abs(alt-ans['field_error']))
            assert abs(alt-ans['field_error'])<1e-10
    print('all tests passed')
