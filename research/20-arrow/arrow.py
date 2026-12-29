"""Step 20. Geometry, scalar matter and a two-level pointer in dust time."""
from geometry import Model,base,save,late,np,fft
from concurrent.futures import ProcessPoolExecutor
import json
G=np.pi
MU=.04
def model(v=0.,g=G,flat=False,**kw):
    h=kw.get('hb',.0005)
    d=0 if flat else 2*h*g
    # Orthogonal channels (low, high with X=+1, high with X=-1).
    # For low, the two X values have identical geometry so only one is needed.
    m=Model(s=[MU,1+MU+d,1+MU-d],w=[.5,.25,.25],**kw)
    if flat:
        m.V+=h*g*np.array([[0.],[1.],[-1.]])
        m.pot=np.exp(-.5j*m.dt*m.V/h)
    m.start=m.start*np.exp(-1j*v*(m.x-1)/h)
    return m
def H(p):
    if p<=0 or p>=1:return 0.
    return -p*np.log2(p)-(1-p)*np.log2(1-p)
def read(m,u,t):
    a,b,c=u/np.sqrt(m.w[:,None])
    C=np.vdot(c,b)/(np.linalg.norm(b)*np.linalg.norm(c))
    # With uniform label prior, P(1|low)=0 and P(1|high)=q.
    q=np.clip((1-C.real)/2,0,1)
    info=H(q/2)-H(q)/2
    d=m.diag(u,t)
    return dict(t=t,accuracy=(1+q)/2,optimal=.5+.25*abs(1-C),information=info,
        real=C.real,imag=C.imag,coherence=abs(C),expand=d['positive_velocity'],
        volume=.5*d['volume0']+.25*(d['volume1']+d['volume2']),energy=d['energy'],
        edge=d['edge'],norm=d['norm'],high_freq=d['high_freq'])
def series(pair):
    key,options=pair
    m=model(**options)
    start=read(m,m.start,0.)
    rows=[start]
    echo=0
    for sign in [-1,1]:
        u=m.start.copy()
        for j in range(1,71):
            u=m.advance(u,m.n(.01),back=sign<0)
            rows.append(read(m,u,sign*j/100))
        echo=max(echo,np.linalg.norm(m.advance(u,m.n(.70),back=sign>0)-m.start))
    rows.sort(key=lambda r:r['t'])
    peak=max(rows[70:],key=lambda r:r['accuracy'])
    gap=np.array([r['accuracy']-s['accuracy'] for r,s in zip(rows[70:],rows[70::-1])])
    i=np.argmax(abs(gap))
    report=dict(case=key,t_peak=peak['t'],peak=peak['accuracy'],end=rows[-1]['accuracy'],
       gap_t=i/100,gap=gap[i],echo=echo,max_edge=max(r['edge'] for r in rows),
       energy_drift=max(abs(r['energy']-start['energy']) for r in rows),
       norm_error=max(abs(r['norm']-1) for r in rows))
    if key in ('write','off','flat','weak','fast'):
        assert max(abs(gap))<1e-10
        assert max(abs(r['imag']+s['imag']) for r,s in zip(rows,rows[::-1]))<1e-10
    if key=='flat':
        assert max(abs(r['accuracy']-.5-.5*np.sin(G*r['t'])**2) for r in rows)<1e-10
    if key=='off':assert max(abs(r['accuracy']-.5) for r in rows)<1e-11
    return report,rows
cases=dict(write={},off=dict(g=0.),flat=dict(flat=True),outward=dict(v=.05),
           inward=dict(v=-.05),weak=dict(g=G/2),fast=dict(g=2*G))
if __name__=='__main__':
    with ProcessPoolExecutor(max_workers=3) as pool:
        res=list(pool.map(series,cases.items()))
    data={k:r[1] for k,r in zip(cases,res)}
    assert max(abs(r['accuracy']-s['accuracy']) for r,s in zip(data['outward'],data['inward'][::-1]))<1.e-10
    # Mixed X populations give conditional memory I/2 for both labels.
    data['mixed']=[dict(r,accuracy=.5,optimal=.5,information=0.,real=0.,imag=0.,coherence=0.) for r in data['write']]
    save('summary.csv',[r[0] for r in res])
    save('samples.csv',[dict(case=k,**r) for k,v in data.items() for r in v])
    (base/'data.json').write_text(json.dumps(data,separators=(',',':')))
