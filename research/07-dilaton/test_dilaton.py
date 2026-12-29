"""Cosmic Origins 07. Homogeneous 9-torus in Einstein units, 8 pi G_10 = 1."""
import numpy as np
from scipy.integrate import solve_ivp
from pathlib import Path
import csv
out=Path(__file__).resolve().parent
def write(name,rows):
    with (out/name).open('w',newline='') as f:
        w=csv.DictWriter(f,fieldnames=rows[0].keys())
        w.writeheader()
        w.writerows(rows)
def solve(mass=None,end=1e10,rtol=1e-10,method='DOP853'):
    # x=ln A, y=ln B. h=(1+t)H. z=(1+t) chi_dot. s=ln(1+t).
    fixed=mass is None
    beta=1/np.sqrt(2)
    def components(x,y,chi):
        a,b=np.exp(x),np.exp(y)
        ma,mb,wb=4/a,2/b,2*b*np.exp(beta*chi)
        vol=a**3*b**6
        U=0 if fixed else 0.5*(mass*chi)**2
        C=.5+6*wb/4+vol*U/4
        return vol,ma,mb,wb,C,U
    def rhs(s,Y):
        x,y,h,k,chi,z=Y
        V,ma,mb,wb,C,U=components(x,y,chi)
        f=np.exp(2*s)/V
        drag=1-3*h-6*k
        dz=0. if fixed else drag*z-6*f*beta*wb-np.exp(2*s)*mass**2*chi
        return [h,k,drag*h+f*(ma+C),drag*k+f*(mb-wb+C),z,dz]
    h0=np.sqrt(40/36)
    grid=np.linspace(0,np.log1p(end),401)
    sol=solve_ivp(rhs,[0,grid[-1]],[0,0,h0,h0,0,0],method=method,t_eval=grid,rtol=rtol,atol=rtol*.01)
    assert sol.success
    x,y,h,k,chi,z=sol.y
    V,ma,mb,wb,C,U=components(x,y,chi)
    rho=(4+3*ma+6*(mb+wb))/V+U+.5*z*z*np.exp(-2*grid)
    constraint=((3*h+6*k)**2-3*h*h-6*k*k)*.5*np.exp(-2*grid)
    err=max(abs(constraint/rho-1))
    assert err<1e-7 and min(x-y)>-1e-9 and min(y-x/3)>-1e-9
    rows=[dict(model='fixed' if fixed else f'mass_{mass}',time=t,A=np.exp(xx),B=np.exp(yy),
               lower_B=np.exp(xx/3),chi=c,slope_A=hh*t/(1+t),slope_B=kk*t/(1+t)) for t,xx,yy,c,hh,kk in
          zip(np.expm1(grid),x,y,chi,h,k)]
    return rows,err
def check_all_states():
    # Exhaust every binary sector for a range of ordered radii. Check the source
    # inequality by reconstructing the full nine directional Einstein sources.
    rng=np.random.default_rng(701)
    w=(np.arange(512)[:,None]>>np.arange(9))&1
    for i in range(100):
        R=np.sort(np.exp(rng.uniform(-3,3,9))) if i else np.ones(9)
        Q,Uvol=rng.uniform(0,10,2)
        M=(4-2*w)/R
        W=2*w*R*np.exp(rng.uniform(-2,2))
        K=rng.uniform(0,5)
        E=(M+W).sum(1)+Q+K+Uvol
        P=M-W+K-Uvol
        F=P+(E-P.sum(1))[:,None]/8
        assert np.all(F[:,:6].sum(1)>=.4*F.sum(1)-1e-10)
    print('Source inequality verified on 51200 samples.')
def modes():
    results=[]
    for d in range(2,9):
        m=9-d
        H=8*np.eye(m)-np.ones((m,m))
        eigen=np.linalg.eigvalsh(H)
        assert np.allclose(eigen,[d-1]+[8]*(m-1))
        results.append(dict(large=d,compact=m,collective=d-1,shape_count=m-1,shape_eigenvalue=8 if m>1 else ''))
    write('restoring-modes.csv',results)
if __name__=='__main__':
    check_all_states()
    modes()
    histories=[]
    for mass,end in [(None,1e10),(1,300),(4,300)]:
        r,e=solve(mass,end)
        r2,e2=solve(mass,end,2e-11,'RK45')
        diff=max(abs(u[key]/v[key]-1) for u,v in zip(r,r2) for key in ['A','B'])
        print(r[-1], 'constraint relative error',e,e2,'max relative radius difference',diff)
        assert diff<2e-7
        histories.extend(r)
    write('trajectories.csv',histories)
