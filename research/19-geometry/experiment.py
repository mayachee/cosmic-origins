from geometry import *
from concurrent.futures import ProcessPoolExecutor
import json
def cases():
    # scalar momentum levels 0,0.2,...,1.2. Narrow and broad states.
    k=np.arange(7)*.2
    w=np.exp(-.5*(k/.50)**2);w[1:]*=2
    return {'split':{},'average':dict(s=[.50],w=[1.]),'weak':dict(lam=.95),'strong':dict(lam=1.60),
            'unequal':dict(w=[.8,.2]),'smooth':dict(s=k*k,w=w/w.sum()),
            'memory36':dict(s=[.36,1.36]),'memory50':dict(s=[.50,1.50]),'memory64':dict(s=[.64,1.64]),
            'low':dict(s=[0.],w=[1.]),'high':dict(s=[1.],w=[1.])}
def simulate(name):
    m=Model(**cases()[name])
    rows,pts,u=trace(m)
    s=rows[-1];q=rows[0]
    v=m.advance(u,m.n(.7),back=True)
    neg=m.advance(m.start,m.n(.7),back=True)
    summary=dict(case=name,end=.70,large=s['large'],positive_velocity=s['positive_velocity'],entropy=s['entropy'],
        mean_volume=sum(m.w[i]*s[f'volume{i}'] for i in range(len(m.w))),
        max_norm_error=max(abs(r['norm']-1) for r in rows),energy_drift=max(abs(r['energy']-q['energy']) for r in rows),
        max_edge=max(r['edge'] for r in rows),max_high=max(r['high_freq'] for r in rows),
        echo_error=np.linalg.norm(m.start-v),time_reversal_error=np.linalg.norm(neg-u.conj()))
    if name=='split': save('trajectory.csv',rows)
    hh=[];detail=[]
    for ts in [early,late]:
        for motion in (False,True):
            if name not in ('split','average','smooth') and (ts==early or motion):continue
            stats,D=m.hist(ts,True,motion)
            label='motion' if motion else 'size'
            hh.append(dict(case=name,basis=label,**stats))
            if name=='split':
                for i,j in product(range(8),repeat=2):
                    detail.append(dict(times=stats['times'],basis=label,left=f'{i:03b}',right=f'{j:03b}',real=D[i,j].real,imag=D[i,j].imag))
    if name.startswith('memory'):save(name+'.csv',rows)
    if detail:save('decoherence.csv',detail)
    # store exact bin masses over [-.5,+.5] relative to x=1
    n=256
    profile=pts[:,:,2048:6144].reshape(71,len(m.w),n,-1).sum(axis=-1)*n
    frames=[]
    for j,r in enumerate(rows):
        frames.append(dict(t=r['t'],density=profile[j].round(7).tolist(),large=r['large'],out=r['positive_velocity'],entropy=r['entropy']))
    return summary,hh,frames
if __name__=='__main__':
    labels=list(cases())
    with ProcessPoolExecutor(max_workers=3) as pool:
        results=list(pool.map(simulate,labels))
    save('cases.csv',[a for a,b,c in results])
    save('histories.csv',[r for a,b,c in results for r in b])
    (base/'frames.json').write_text(json.dumps({a['case']:c for a,b,c in results},separators=(',',':')))
