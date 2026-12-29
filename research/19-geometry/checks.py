from experiment import *
def check(pair):
    title,options=pair
    m=Model(**options);u=m.advance(m.start,m.n(.70));d=m.diag(u,.70)
    checks=dict(test=title,N=m.N,dt=m.dt,hb=m.hb,vol0=d['volume0'],vol1=d['volume1'],match=d['position_match'],entropy=d['entropy'],edge=d['edge'])
    for name,t in [('late',late),('early',early),('turn',(-.50,.50))]:
        for motion in [False,True]:
            if name=='turn' and not motion:continue
            r,D=m.hist(t,True,motion)
            code=name+('_motion' if motion else '_size')
            checks[code+'_I']=r['interference']
            checks[code+'_switch']=r['switches']
            # Any union of these 8 histories: maximum deviation from addition of diagonal weights.
            flags=np.array(list(product((0,1),repeat=len(D))))
            diff=np.einsum('ij,jk,ik->i',flags,D-np.diag(D.diagonal()),flags).real
            checks[code+'_union']=max(abs(diff))
            if title=='reference' and name=='turn':
                print('motion before/after',D.diagonal().real,flush=True)
    return checks
def energy():
    m=Model()
    for i,f in enumerate(m.start):
        f=f/np.linalg.norm(f)
        Hf=ifft(-.5*m.p**2*fft(f))+m.V[i]*f
        mean=np.vdot(f,Hf).real
        var=np.linalg.norm(Hf-mean*f)**2
        print('sector',i,'mean energy',mean,'variance',var,'bound nonnegative',var/(mean**2+var))
    # Higher-order splitting independent check for the unprojected wave function.
    def part(u,t):
        a=np.exp(-.5j*t*m.V/m.hb)
        return a*ifft(np.exp(.5j*t*m.p**2/m.hb)*fft(u*a))
    d=1/(2-2**(1/3))
    u=m.start.copy()
    for i in range(350):
        for z in [d,1-2*d,d]:u=part(u,z*.002)
    print('Fourth order volumes',m.diag(u,.7)['volume0'],m.diag(u,.7)['volume1'])
    for dt in [.002,.001,.0005]:
        trial=Model(dt=dt)
        z=trial.advance(trial.start,trial.n(.7))
        print('dt',dt,'L2 error vs higher order',np.linalg.norm(z-u))
if __name__=='__main__':
    tasks=[('reference',{}),('grid x2',dict(N=16384)),('half time step',dict(dt=.0005)),
           ('both refined',dict(dt=.0005,N=16384)),('different box',dict(N=7680,L=1.875,r=.69)),
           ('broader packet',dict(hb=.001,width=.018)),('narrower packet',dict(hb=.00025,width=.009,N=16384))]
    with ProcessPoolExecutor(max_workers=3) as pool:rows=list(pool.map(check,tasks))
    save('convergence.csv',rows)
    energy()
