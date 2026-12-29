from collective import *
import csv
def brute(N,h):
    size=2**N
    number=np.array([k.bit_count() for k in range(size)])
    Z=N-2*number
    H=np.diag(-Z**2/(2.*N))
    for i in range(size):
        for j in range(N):H[i,i^(1<<j)]=-h
    _,vectors=np.linalg.eigh(H)
    P=np.bincount(number,weights=vectors[:,0]**2)
    m,p,_=ground(N,h)
    assert np.max(abs(P-np.r_[p,p[::-1]]/2))<1e-7
    return np.max(abs(P-np.r_[p,p[::-1]]/2))
def check():
    print('Full matrices, max error',max(brute(N,h) for N in (3,5,7,9) for h in [.5,1.,1.25]))
    b=0
    for N in (7,63,511,4095,65535):
        m,p,_=ground(N,1.,0.)
        b=max(b,np.sum(abs(p-2*binom.pmf(np.arange(len(p)),N,.5))))
    print('Noninteracting binomial check',b)
    assert b<1e-8
    print('Leading threshold estimate h/J',np.sqrt(1-analyze(7,1,1,stats(catalogue()[0]))['critical']**2),flush=True)
def trial(t):
    i,h,s,method=t
    r=catalogue()[i-1]
    N=65535;J=1. if h!=0 else 0.
    h=h or 1.
    data=analyze(N,h,J,stats(r))
    m=data['order']*s
    sol=evolve(r,noise=(1-m)/2,method=method,tol=1e-11)
    w=np.array([sol['If'],sol['Ig'],sol['two_C']])
    actual=[(w@mu,w@V@w) for mu,V in local()]
    res=analyze(N,h,J,actual)
    k={1:'branch',-1:'opposite',0:'all'}[s]
    return dict(rank=i,sector=s,J=J,h=h,method=method,m=m,reference_mean=data[k+'_mean'],reference_sd=data[k+'_sd'],trajectory_mean=res[k+'_mean'],trajectory_sd=res[k+'_sd'],**sol)
if __name__=='__main__':
    check()
    tasks=[(i,.5,s,'DOP853') for s in [-1,0] for i in range(1,119)]
    tasks.extend((1,h,s,'DOP853') for h in [0,.25,.5,.75,.8,.802,.803,.85,1,1.25] for s in [1,0,-1])
    tasks.extend((i,h,1,'RK45') for i in [1,77,118] for h in [.49,.5,.51,.8,.802,.803,.85])
    with ProcessPoolExecutor(max_workers=4) as pool:
        data=list(pool.map(trial,tasks))
    save('checks.csv',data)
    print('opposite and all',Counter((r['sector'],r['outcome']) for r in data[:236]))
    print('rank 1 positive',[(r['J'],r['h'],r['outcome']) for r in data[236:266] if r['sector']==1])
    print('rank 77 test',[(r['h'],r['outcome']) for r in data[266:] if r['rank']==77])
    print('max constraint',max(r['max_constraint'] for r in data))
