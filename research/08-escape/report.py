from run import *
import numpy as np,csv
def read(name):
    f=Path('runs')/(name+'.csv')
    a=np.genfromtxt(f,names=True,delimiter=',')
    return np.sort(a,order='id') if 'id' in a.dtype.names else a
def save(name,rows):
    with open(name+'.csv','w') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader(); w.writerows(rows)
def result(a,col='small'):
    return (a['large']==3)&(a[col]==6)
def measure(a):
    good=result(a)
    assert np.max(a['err'])<5e-5
    assert len(np.unique(a['id']))==len(a)
    assert np.all(a['events']-2*a['reforms']==a['free'])
    return dict(n=len(a),free3=int(sum(a['free']==3)),large3=int(sum(a['large']==3)),pass36=int(sum(good)),
        strict=int(sum(result(a,'strict'))),loose=int(sum(result(a,'loose'))),
        any_reformation=int(sum(a['reforms']>0)),max_error=max(a['err']),
        **{'split'+str(d):int(sum((a['large']==d)&(a['small']==9-d))) for d in range(10)})
if __name__=='__main__':
    scan=[];checks=[]
    for k in K:
        ctrl=read(f'sym{k}')
        radii=np.array([ctrl['R'+str(i)] for i in range(1,10)])
        assert np.ptp(radii,axis=0).max()<1.e-9
        for g in G:
            a=read(f'k{k}_g{g}')
            scan.append(dict(k=k,gamma=g,**measure(a)))
        a=read(f'k{k}_g0.4')
        for f in ['fine','late','extended','irreversible']:
            b=read(f+str(k));ref=a[:len(b)]
            assert np.all(b['id']==ref['id'])
            paired=result(ref)&result(b)&(b['identity']==ref['identity'])
            checks.append(dict(k=k,variant=f,original=int(result(ref).sum()),same3=int(sum(paired)),**measure(b)))
        print(k,'initial/late/extended',[(r['original'],r['pass36'],r['same3']) for r in checks[-4:]])
    save('scan',scan);save('controls',checks)
    y=2*np.cos(np.pi/9); t=np.sqrt(y*y-1)
    print('k critical',np.sqrt(1.5)*t/(2+t*t+y))
    for seed in [100002,100005]:
        a=read('trace'+str(seed))
        print('seed',seed)
        for s in [7,9,14,24]:
            r=a[64*s]
            print(s,'Q',r['Q'],'radii',sorted([r['R'+str(i)] for i in range(1,10)]))
    c=.1*np.sqrt(2/3)
    def force(b,Q):
        x=b*b-1
        return (Q+4/b*(c+(x*x-x+2*c*c)/np.hypot(c,x)))/8
    a=read('trace100002')[-1]
    b=a['R1']
    print('force at observed radius for 100002',force(b,a['Q']))
    assert abs(force(b,a['Q']))<1e-5
