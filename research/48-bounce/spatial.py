"""Closed-space correlated sign trials, including the homogeneous mode."""
from bounce import *
from scipy.stats import norm
def setup(res=8):
    xyz=sites(res)
    r=np.linalg.norm(xyz,axis=1)
    angle=chi*r/res
    dirs=xyz/np.maximum(r[:,None],1.)
    pts=np.column_stack([np.cos(angle),np.sin(angle)[:,None]*dirs])
    dots=np.round(pts@pts.T,14)
    vals,ind=np.unique(dots.ravel(),return_inverse=True)
    return xyz,np.arccos(vals.clip(-1,1)),ind.reshape(dots.shape)
def trial(case,geo,num=4096,seed=48001,L=Lref,mass=1.,choice='instant',nmax=128):
    xyz,d,idx=geo
    w,_=power_closed(L,mass,nmax,choice)
    sd=sqrt(w.sum())
    corr=kernel(w/w.sum(),d)
    C=corr[idx]
    C.flat[::len(C)+1]+=1e-10
    chol=np.linalg.cholesky(C)
    rng=np.random.default_rng(seed)
    ends=np.where(abs(xyz[:,0])==8)[0]
    coarse=(xyz%2==0).all(axis=1)
    data=[]
    for j in range(0,num,256):
        arr=chol@rng.standard_normal((len(C),256))
        a=arr[ends[0]]*arr[ends[1]]>0
        data.append(np.stack([arr.min(0),arr.max(0),arr[coarse].min(0),arr[coarse].max(0),a,arr[len(C)//2],(arr>0).mean(0)],axis=1))
        if j==0 and case=='base':
            pp=(arr>0).mean(0)
            keep=[]
            for mask in [pp==1,(pp>.3)&(pp<.7),pp==0]:
                keep.append(arr[:,np.flatnonzero(mask)[0]])
            np.savez(out/'examples.npz',xyz=xyz,fields=keep)
    data=np.vstack(data)
    lo,hi,lo2,hi2,agree,center,f=data.T
    gap=kernel(w/w.sum(),2*chi)
    pair=1-acos(gap)/pi
    assert abs(agree.mean()-pair)<5*sqrt(pair*(1-pair)/num)
    np.savetxt(out/(case+'.csv'),data,delimiter=',',comments='',header='min,max,coarse_min,coarse_max,ends_agree,center,positive_share')
    print(case,'N, sd, theory pair, sample pair, coarse agreement, hom. share',num,sd,pair,agree.mean(),np.mean((lo2>0)|(hi2<0)),w[0]/w.sum(),flush=True)
    rows=[]
    for name,kws in [('none',{}),('pre',dict(before=1)),('post',dict(after=1)),('reverse',dict(before=-1)),('pre_5pct',dict(before=.05)),('post_5pct',dict(after=.05)),('opposite',dict(before=1,after=-1))]:
        mu=response(L,mass,**kws)[-1]
        b=mu/sd
        a=(lo+b>0).sum()
        neg=(hi+b<0).sum()
        mixed=num-a-neg
        row=[case,name,L,mass,choice,nmax,seed,num,b,a,neg,mixed,ndtr(b),ndtr(-b)]
        if name=='none' or case=='base' or name=='pre':print(name,'shift, all positive, all negative, mixed',b,a,neg,mixed,flush=True)
        rows.append(row)
    return rows
if __name__=='__main__':
    geo=setup()
    with (out/'grids.csv').open('w',newline='') as file:
        wr=csv.writer(file)
        wr.writerow('case,force,L,m_H,initial_state,nmax,seed,trials,shift_in_sigma,all_matter,all_antimatter,mixed,point_matter,point_antimatter'.split(','))
        for i,(case,kw) in enumerate([('base',dict(num=8192)),('no_contraction',dict(L=0)),('longer',dict(L=1.)),('alternative',dict(choice='drift')),('mass2',dict(mass=2.)),('mass3',dict(mass=3.))]):
            wr.writerows(trial(case,geo,seed=48001+i,**kw))
            file.flush()
