"""Probability distribution of the common integer charge, via a generating function."""
import numpy as np
def distribution(U,Nbins=1024):
    n2=np.arange(1,len(U)+1)**2
    A,B,C=U[:,:2,:2],U[:,:2,2:],U[:,2:,:2]
    Z=np.linalg.solve(A.conj().transpose(0,2,1),C.conj().transpose(0,2,1))
    vals=np.linalg.svd(Z,compute_uv=False)
    assert vals.max()<1
    # Normalization of the pure squeezed state
    logdet=np.log1p(-vals**2).sum(axis=1)
    pvac=np.exp(n2@logdet)
    # Independent out-particle form, det(1+BB*)^(-1)
    pvac2=np.exp(-n2@np.log1p(np.linalg.svd(B,compute_uv=False)**2).sum(axis=1))
    assert abs(pvac-pvac2)<1e-7
    w=np.exp(-2j*np.pi*np.arange(Nbins)/Nbins)
    pos=abs(Z[:,0,1])**2/np.exp(logdet)
    neg=abs(Z[:,1,0])**2/np.exp(logdet)
    gen=np.exp(-n2@np.log1p(pos[:,None]*(1-w)+neg[:,None]*(1-w.conj())))
    p=np.fft.fftshift(np.fft.ifft(gen))
    q=np.arange(-Nbins//2,Nbins//2)
    assert abs(p.imag).max()<1e-10 and p.real.min()>-1e-10
    p=p.real
    return pvac,q,p
def stats(U):
    pv,q,p=distribution(U)
    return [pv,p[q>0].sum(),p[q==0].sum(),p[q<0].sum(),q@p]
