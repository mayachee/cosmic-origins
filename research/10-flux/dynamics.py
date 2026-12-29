"""10D Einstein-Maxwell, one flat factor and four round two-spheres."""
import numpy as np
from pathlib import Path
import csv
root=Path(__file__).resolve().parent
def save(file,rows):
    with (root/file).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=list(rows[0]));w.writeheader();w.writerows(rows)
def init(lam,noise,z):
    v=noise*(z-z.mean(axis=0))
    h=np.sqrt((lam-.75+(v*v).sum(axis=0))/36.)
    return np.vstack([np.full_like(v,.25),h,h+v])
def rhs(y,lam):
    x=y[:4];h=y[4];q=y[5:]
    L=(lam-(x*x).sum(axis=0))/4;theta=h+2*q.sum(axis=0)
    return np.concatenate([-2*x*q,(L-h*theta)[None],L+2*x*x-x-q*theta])
def step(y,lam,h):
    a=rhs(y,lam);b=rhs(y+h*a/2,lam);c=rhs(y+h*b/2,lam);d=rhs(y+h*c,lam)
    return y+(h/6)*(a+2*b+2*c+d)
def error(y,lam):
    x,h,q=y[:4],y[4],y[5:]
    return np.abs(((h+2*q.sum(axis=0))**2-h*h-2*(q*q).sum(axis=0))/2+(x-x*x).sum(axis=0)-lam)
def fixed(lam,n):
    if n==0:return 0.,np.sqrt(lam/36)
    x=(2+np.sqrt(4-(8-n)*lam))/(8-n)
    return x,np.sqrt((x-2*x*x)/(9-2*n))
def classify(y,lam,tol=1e-4):
    # -1 means no match, 0 is nine expanding, 3 is three expanding
    status=np.full(y.shape[1],-1,dtype=int)
    for n in range(4):
        if n and not n/4<lam<4/(8-n):continue
        xstar,hstar=fixed(lam,n)
        compact=(abs(y[:4]-xstar)<tol)&(abs(y[5:])<tol) if n else np.zeros_like(y[:4],bool)
        large=(y[:4]<tol)&(abs(y[5:]-hstar)<tol)
        keep=(compact.sum(0)==n)&(large.sum(0)==4-n)&(abs(y[4]-hstar)<tol)
        status[keep]=n
    return status
def evolve(lam,noise,z,scale=1):
    y=init(lam,noise,z)
    maxerr=error(y,lam)
    snapshots={}
    for start,end,h in [(0,2,.0025),(2,10,.025),(10,100,.1),(100,200,.1)]:
        for i in range(round((end-start)/h)*scale):
            y=step(y,lam,h/scale)
            maxerr=np.maximum(maxerr,error(y,lam))
        assert np.isfinite(y).all() and np.all(y[:4]>0)
        if end>=100:snapshots[end]=y.copy()
    return snapshots,maxerr
def run():
    rng=np.random.default_rng(91370)
    z=rng.standard_normal((4,2000))
    np.savetxt(root/'starting-draws.csv',z.T,delimiter=',',header='z1,z2,z3,z4',comments='')
    rows=[]
    for lam,noise in [(.775,v) for v in [0.,.1,.5,1.]]+[(v,1.) for v in [.755,.79,.805]]:
        samples,err=evolve(lam,noise,z)
        y=samples[200];a=classify(y,lam);b=classify(samples[100],lam)
        row=dict(lam=lam,noise=noise,total=len(a),all9=int(sum(a==0)),three=int(sum(a==3)),unresolved=int(sum(a<0)),three_at_100=int(sum(b==3)),three_tight=int(sum(classify(y,lam,1e-6)==3)),max_constraint_error=err.max())
        assert row['total']==row['all9']+row['three']+row['unresolved']
        print(row,flush=True)
        rows.append(row)
        if lam==.775 and noise==1.:
            np.savetxt(root/'final-states.csv',np.vstack([a,y,err]).T,delimiter=',',header='compact_pairs,x1,x2,x3,x4,h,g1,g2,g3,g4,peak_constraint_error',comments='')
            print('sample indices',np.where(a==3)[0][:10],flush=True)
    save('scan.csv',rows)
if __name__=='__main__':run()
