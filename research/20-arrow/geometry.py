"""Closed FLRW, dust time, compact massless scalar. Periodic spectral grid with a smooth regulator outside the region used."""
from pathlib import Path
import csv
import numpy as np
from scipy.fft import fft,ifft,fftfreq
from itertools import product
base=Path(__file__).resolve().parent
def save(name,rows):
    with open(base/name,'w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0]);w.writeheader();w.writerows(rows)
class Model:
    def __init__(self,s=(0.,1.),w=(.5,.5),N=8192,dt=.001,L=2.,hb=.0005,width=.0127,lam=1.25,r=.63):
        self.dt=dt;self.hb=hb;self.N=N;self.dx=L/N;self.s=np.array(s);self.w=np.array(w)
        assert np.isclose(sum(w),1)
        self.x=x=1+(np.arange(N)-(N-1)*.5)*self.dx
        self.p=p=hb*2*np.pi*fftfreq(N,self.dx)
        # Grid centered at 1. Continue x smoothly into a bounded region near edges.
        q=np.abs(x-1);a=L/2-r
        y=1+np.sign(x-1)*np.where(q<r,q,r+a/np.pi*np.sin(np.pi*(q-r)/a))
        # Make the continuation periodic via a smooth taper to 1.
        z=np.clip((q-r)/a,0.,1.)
        y=1+(y-1)*(1-z**3*(10-15*z+6*z*z))
        self.V=lam*y**2-3*y**(2/3)+self.s[:,None]/(2*y**2)
        self.pot=np.exp(-.5j*dt*self.V/hb)
        self.kin=np.exp(.5j*dt*p**2/hb)
        u=np.exp(-((x-1)/width)**2/4)
        self.start=np.sqrt(self.w[:,None])*u/np.linalg.norm(u)
    def advance(self,u,steps,back=False):
        if steps==0:return u.copy()
        a=self.pot.conj() if back else self.pot
        b=self.kin.conj() if back else self.kin
        f=u*a;v=a*a
        for i in range(steps):
            f=ifft(fft(f)*b)
            f*=a if i==steps-1 else v
        return f
    def n(self,t):
        j=round(t/self.dt)
        assert abs(t-j*self.dt)<1e-9
        return j
    def diag(self,u,t):
        x=self.x;p=self.p
        a=abs(u)**2
        b=abs(fft(u,norm='ortho'))**2
        prop=a.sum(axis=1)
        pos=a@(x>1);right=b@(p<0)+b[:,0]*.5
        E=(a*self.V).sum()-(b@(p*p)).sum()/2
        ev=np.linalg.eigvalsh(u@u.conj().T).clip(0)
        entropy=-np.sum(ev*np.log2(ev.clip(1e-100)))
        r=dict(t=t,norm=prop.sum(),energy=E,entropy=entropy,large=pos.sum(),positive_velocity=right.sum(),
               edge=(a@(abs(x-1)>.58)).sum(),high_freq=(b@(abs(p)>.8*np.max(p))).sum())
        for j in range(len(self.w)):
            r.update({f'x{j}':(a[j]@x)/prop[j],f'v{j}':-(b[j]@p)/prop[j],f'volume{j}':(a[j]@(x*x))/prop[j],
                      f'large{j}':pos[j]/prop[j],f'out{j}':right[j]/prop[j]})
        if len(self.w)==2:
            r['overlap']=abs(np.vdot(u[0],u[1]))/np.sqrt(prop.prod())
            r['position_match']=pos[0]+prop[1]-pos[1]
        return r
    def hist(self,times,check=False,motion=False):
        u=self.start[None,:,:].copy()
        old=0;leak=0;high=0
        for t in times:
            n=self.n(t)
            u=self.advance(u,abs(n-old),back=n<old)
            if check:
                leak=max(leak,(abs(u[...,abs(self.x-1)>.58])**2).sum())
                high=max(high,(abs(fft(u,norm='ortho')[...,abs(self.p)>.8*max(self.p)])**2).sum())
            if motion:
                f=fft(u)
                u=ifft(np.stack([f*(self.p>=0),f*(self.p<0)],axis=1).reshape(-1,len(self.w),self.N))
            else:
                u=np.stack([u*(self.x<1),u*(self.x>1)],axis=1).reshape(-1,len(self.w),self.N)
            old=n
        f=u.reshape(len(u),-1);D=f@f.conj().T
        q=D.diagonal().real
        off=D-np.diag(q)
        assert abs(q.sum()-1)<1e-10 and abs(D.sum()-1)<1e-10
        return dict(times='/'.join(map(str,times)),all_small=q[0],all_large=q[-1],switches=q[1:-1].sum(),
                    interference=abs(off).sum(),max_pair=abs(off).max(),edge=leak,high=high),D
def trace(model,end=.70):
    u=model.start.copy()
    rows=[];pts=[]
    for j in range(round(end*100)+1):
        if j:u=model.advance(u,model.n(.01))
        rows.append(model.diag(u,j/100))
        pts.append(abs(u)**2)
    return rows,np.array(pts),u
late=(.50,.60,.70)
early=(.05,.15,.25)
