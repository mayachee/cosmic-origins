"""Group X eigenstrings of equal rotation frequency, retaining exact multiplicities."""
from arrow import *
from collections import Counter
def pack(speeds):
    c=Counter({0:1})
    for speed in speeds:
        d=Counter()
        for freq,n in c.items():
            for sign in (-1,1): d[freq+sign*speed]+=n
        c=d
    return np.array(list(c))*np.pi/2,np.array(list(c.values()))/2**len(speeds)
def trial(pair):
    name,speeds,kw=pair
    freq,w=pack(speeds)
    if name=='rms':freq/=np.sqrt(10.5)
    if name=='budget':freq/=9
    m=Model(s=1+MU+.001*freq,w=w,**kw)
    # Only the high scalar rotates the memories. Low always reads all zero.
    rows=[]
    for sign in [1,-1]:
        u=m.start.copy()
        for j in range(71):
            if j:u=m.advance(u,m.n(.01),back=sign<0)
            elif sign<0:continue
            zero=np.sqrt(w)@u
            r=float(np.clip(np.vdot(zero,zero).real,0.,1.))
            rows.append(dict(case=name,t=sign*j/100,accuracy=1-r/2,information=H((1-r)/2)-H(r)/2,
                       edge=np.sum(abs(u[:,abs(m.x-1)>.58])**2),norm=np.sum(abs(u)**2)))
    rows.sort(key=lambda r:r['t'])
    assert max(abs(a['accuracy']-b['accuracy']) for a,b in zip(rows,rows[::-1]))<1e-10
    return rows
if __name__=='__main__':
    jobs=[('one',[2],{}),('nine',[2]*9,{}),('varied',[1,2,3]*3,{}),
          ('varied_fine',[1,2,3]*3,dict(N=12288,dt=.0005,r=.69)),
          ('rms',[1,2,3]*3,{}),('budget',[1,2,3]*3,{})]
    with ProcessPoolExecutor(max_workers=3) as p:res=list(p.map(trial,jobs))
    data=json.loads((base/'data.json').read_text())
    assert max(abs(a['accuracy']-b['accuracy']) for a,b in zip(data['write'],res[0]))<1e-10
    save('registers.csv',sum(res,[]))
    for rows in res:
        ok=[r for r in rows[70:] if r['accuracy']>.99]
        print(rows[0]['case'],ok[0]['t'] if ok else None,ok[-1]['t'] if ok else None,len(ok),rows[-1]['accuracy'],max(r['edge'] for r in rows))
    print('varied refinement',max(abs(a['accuracy']-b['accuracy']) for a,b in zip(*res[2:4])))
