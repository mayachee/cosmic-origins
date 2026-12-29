"""Closed S3 bounce. Dimensionless conformal time, positive/negative frequency transfer."""
import numpy as np
from scipy.integrate import solve_ivp
import csv
from charge import stats
MU=np.array([1.,2.])
S=.5
T=.8
L=1000.  # a_b times reduced Planck mass
def potential(t,n,g,om,s=S,tau=T):
    w2=n[:,None]**2+MU**2*(1+(s*t)**2)
    h=g*np.exp(-.5*(t/tau)**2-1j*om*t)
    return w2,h

def basis(t,n,s,order=2):
    # Adiabatic frequency through two derivatives, with analytic amplitude derivative.
    a=n[:,None]**2+MU**2
    b=(s*MU)**2
    w=np.sqrt(a+b*t*t)
    wp=b*t/w
    if order==0:return w,wp
    h=-b*a/4+3*b**2*t**2/8
    return w+h/w**5,wp+3*b**2*t/(4*w**5)-5*h*wp/w**6

def project(q,p,w,wp):
    r=(p+wp[:,:,None]/(2*w[:,:,None])*q)*1j/w[:,:,None]
    norm=np.sqrt(w[:,:,None]/2)
    return np.concatenate([norm*(q+r),norm*(q-r)],axis=1)

def counts(U):
    # (a_V,b_D,b_V^dag,a_D^dag) in the complex column (V,D^dag).
    B,C=U[:,:2,2:],U[:,2:,:2]
    top=np.sum(abs(B)**2,axis=2)
    bot=np.sum(abs(C)**2,axis=2)
    return np.stack([top[:,0],bot[:,0],bot[:,1],top[:,1]],axis=1)

def solve(g=1.,om=4.,N=16,end=10.,s=S,tau=T,rtol=2e-10,order=2,history=False):
    n=np.arange(1,N+1,dtype=float)
    w,wp=basis(-end,n,s,order)
    Q=np.eye(2)[None,:,:]/np.sqrt(2*w[:,:,None])
    P=(-1j*w-wp/(2*w))[:,:,None]*Q
    state=np.stack([np.concatenate([Q,Q],axis=2),np.concatenate([P,P.conj()],axis=2)])
    def rhs(t,z):
        q,p=z.reshape(2,N,2,4)
        w2,h=potential(t,n,g,om,s,tau)
        a=-w2[:,:,None]*q
        a[:,0,:]-=h*q[:,1,:]
        a[:,1,:]-=h.conjugate()*q[:,0,:]
        return np.stack([p,a]).ravel()
    times=np.linspace(-end,end,401) if history else [end]
    sol=solve_ivp(rhs,(-end,end),state.ravel(),method='DOP853',rtol=rtol,atol=rtol*.005,t_eval=times)
    assert sol.success
    q,p=sol.y[:,-1].reshape(2,N,2,4)
    w,wp=basis(end,n,s,order)
    U=project(q,p,w,wp)
    occ=counts(U)
    J=np.diag([1,1,-1,-1])
    normerr=np.max(abs(U.conj().transpose(0,2,1)@J@U-J))
    singular2=np.linalg.svd(U[:,:2,2:],compute_uv=False)**2
    ent=np.sum(np.log1p(singular2)+singular2*np.log1p(1/np.maximum(singular2,1e-280)),axis=1)
    W=np.sqrt(potential(end,n,g,om,s,tau)[0])
    en=np.sum(occ.reshape(N,2,2).sum(axis=2)*W,axis=1)
    a2=1+(s*end)**2
    hub=s*s*end/a2
    weight=n**2
    sums=weight@occ
    v,vb,d,db=sums
    summary=[g,om,v,vb,d,db,v-vb,d-db,weight@ent,(weight@en)/(6*np.pi**2*L**2*a2*(1+hub**2)),normerr,*stats(U)]
    hist=[]
    if history:
        for j,t in enumerate(sol.t):
            q,p=sol.y[:,j].reshape(2,N,2,4)
            w2,h=potential(t,n,g,om,s,tau)
            mat=w2[:,:,None]*np.eye(2)[None]+np.array([[0,h],[h.conjugate(),0]])[None]
            eig,V=np.linalg.eigh(mat)
            assert eig.min()>0
            Vh=V.conj().transpose(0,2,1)
            freq=np.sqrt(eig)
            ui=project(Vh@q,Vh@p,freq,np.zeros_like(freq))
            obs=counts(ui).reshape(N,2,2).sum(axis=2)
            energy=np.sum(weight[:,None]*freq*obs)
            a2=1+(s*t)**2
            hub=s*s*t/a2
            frac=energy/(6*np.pi**2*L**2*a2*(1+hub**2))
            hist.append([t,np.sqrt(a2),abs(h),energy,frac])
    return np.array(summary),np.column_stack([n,n**2,occ,ent,en]),np.array(hist)
titles='g,omega,V,Vbar,D,Dbar,QV,QD,reduced_entropy_nats,late_energy_fraction,norm_error,P_vac,P_positive,P_zero,P_negative,mean_charge_from_P'
if __name__=='__main__':
    with open('scan.csv','w',newline='') as f,open('modes.csv','w',newline='') as m:
        f.write(titles+'\n')
        m.write('g,omega,n,degeneracy,V,Vbar,D,Dbar,reduced_entropy_nats,conformal_energy\n')
        for g in [0,.25,.5,1.,1.5]:
            for om in [-8,-6,-4,-2,0,2,4,6,8]:
                isref=g==1 and om==4
                y,modes,h=solve(g,om,history=isref)
                csv.writer(f).writerow(y)
                csv.writer(m).writerows([[g,om,*row] for row in modes])
                if isref:np.savetxt('history.csv',h,delimiter=',',header='eta,a_over_ab,pulse_magnitude,instant_conformal_energy,instant_fraction',comments='')
    print(titles)
    print(np.loadtxt('scan.csv',delimiter=',',skiprows=1)[[0,29,31,33,35,42]])
