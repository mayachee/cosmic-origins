from model import *
from validate import benchmark
from concurrent.futures import ProcessPoolExecutor
from collections import Counter
def check(t):
    i,v,e,eta,method=t
    r,z=run(1,v,e,eta,method=method,tol=1e-11,history=True)
    x=np.exp(-2*z.y[:4,-1]);h=z.y[5:10,-1]
    # Separately solve for a late state with just spheres 1 and 2 finite
    a=setup(1)[1][:2]
    xx=lambda L:(1+np.sqrt(1-8*a*L))/(4*a)
    L=brentq(lambda L:4*L+a@xx(L)**2-lam,0,.1/a.max(),xtol=1e-17)
    H=np.sqrt(L/5)
    dist=max(abs(np.r_[x,h]-np.r_[xx(L),0,0,0,0,H,H,H]))
    if dist<1e-6 and not z.status:out='5 growing'
    elif z.status:out='contract'
    elif r['distance']<1e-6:out='1 growing'
    else:out='unclassified'
    del r['d'],r['outcome'],r['distance']
    return dict(index=i,method=method,result=out,error5=dist,**r,**{f'x{j+1}':w for j,w in enumerate(x)},**{k:w for k,w in zip(['h1','h2','h3','h4','H'],h)})
if __name__=='__main__':
    print('All plus at (2,4,7,7)',setup(1),spectrum(1)[0],flush=True)
    dirs=directions()
    jobs=[(0,dirs[0],0,1e-4,method) for method in ['RK45','DOP853']]
    jobs.extend((i,v,e,eta,'DOP853') for eta in [1e-4,benchmark(1)] for e in [1e-5,1e-4,1e-3] for i,v in enumerate(dirs))
    jobs.extend((i,dirs[i],1e-4,1e-4,'RK45') for i in [0,2,5,10,17,25])
    with ProcessPoolExecutor(max_workers=5) as pool:
        rows=list(pool.map(check,jobs))
    save('counterexample.csv',rows)
    for eta in [1e-4,benchmark(1)]:
        for e in [0,1e-5,1e-4,1e-3]:
            print(eta,e,Counter(r['result'] for r in rows if r['eta']==eta and r['eps']==e and r['method']=='DOP853'))
    for r in rows:
        if r['method']=='RK45':
            match=next(t for t in rows if t['method']=='DOP853' and t['index']==r['index'] and t['eps']==r['eps'] and t['eta']==r['eta'])
            assert match['result']==r['result']
    print('max constraint error',max(r['constraint'] for r in rows))
