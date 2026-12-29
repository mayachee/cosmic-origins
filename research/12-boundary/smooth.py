"""Phenomenological stress test only. No microscopic source or quantized stress assumed."""
from cap import *
from scipy.integrate import solve_bvp
def sources(u,C,power):
    rho=C*(1+u*u)**(-power)
    D=-2*power*u*u*rho/(1+u*u)
    return rho,D,rho/4-7*D/8,rho/4+D/8
def ball(C,power=5,cut=1e-5,tol=1e-9):
    # z=tau/T, p=kT, u=kA, f=A', b=log R, r=b'/k
    def forces(y):
        u=y[0];xx=np.exp(-2*y[2:6])
        ax2=(xx.T*a).T*xx
        L=(lam-ax2.sum(axis=0))/4
        rho,D,Qa,Qb=sources(u,C,power)
        return L+Qa,L+2*ax2-xx+Qb
    def fun(z,y,p):
        u,f=y[:2];r=y[6:];P=r.sum(axis=0)
        Fa,Fb=forces(y)
        return p[0]*np.vstack([f,-u*Fa/K-2*f*P,r,-Fb/K-(f/u+2*P)*r])
    def bc(left,right,p):
        d=cut*p[0]
        Fa,Fb=forces(left)
        return np.r_[left[0]-d,left[1]-1,left[6:]+d*Fb/(2*K),right[1],right[6:]]
    z=np.linspace(cut,1,101)
    guess=np.vstack([np.sin(z*np.pi/2),np.cos(z*np.pi/2),np.repeat(b0[:,None],len(z),axis=1),np.zeros((4,len(z)))])
    sol=solve_bvp(fun,bc,z,guess,p=[np.pi/2],tol=tol,bc_tol=1e-13,max_nodes=20000)
    assert sol.success,sol.message
    u,f=sol.y[:2];r=sol.y[6:];P=r.sum(0)
    xx=np.exp(-2*sol.y[2:6])
    E=lam+(a[:,None]*xx**2-xx).sum(0)+sources(u,C,power)[0]
    constraint=-K*(2*f/u*P+2*P**2-(r*r).sum(0))-E
    y=np.r_[sol.y[2:6,-1],np.log(u[-1]/k),np.zeros(5)]
    return sol,y,max(abs(constraint))
def evolution(C,power=5,cut=1e-5,tol=1e-9,method='DOP853'):
    cap,y0,err=ball(C,power,cut,tol)
    def forward(t,y):
        dy=rhs(t,y)
        rho,D,Qa,Qb=sources(k*np.exp(y[4]),C,power)
        dy[9]+=Qa;dy[5:9]+=Qb
        return dy
    sol=solve_ivp(forward,[0,420],y0,method=method,rtol=1.e-11,atol=1.e-13,events=stop,dense_output=True)
    assert sol.success
    y=sol.y;x=np.exp(-2*y[:4]);h=y[5:9];H=y[9];theta=H+2*h.sum(0)
    rho,D,_,_=sources(k*np.exp(y[4]),C,power)
    residual=.5*(theta**2-H**2-2*(h*h).sum(0))+(x-a[:,None]*x*x).sum(0)-lam-rho
    diff=np.abs(np.r_[x[:,-1]-x3,h[:,-1]-[0,0,0,h3],H[-1]-h3]).max()
    state='contracts' if sol.status else 'three' if diff<1e-6 else 'unclassified'
    row=dict(C=C,power=power,cut=cut,cap_length=cap.p[0]/k,circle_at_turn=np.exp(y0[4]),R4_turn=np.exp(y0[3]),initial_sum_accel=D[0]/2,cap_error=err,time_error=abs(residual).max(),outcome=state,time_end=sol.t[-1],fixed_point_distance=diff)
    return cap,sol,row
if __name__=='__main__':
    rows=[];traces=[];balls=[]
    for power in [3,5,7]:
        for C in [-.001,-.0001,-.00001,.00001,.0001,.001]:
            ballsol,sol,row=evolution(C,power)
            rows.append(row)
            print(C,power,row['outcome'],row['cap_error'],row['time_error'],row['time_end'],flush=True)
            if power==5:
                for z in np.linspace(1e-5,1,201):
                    yy=ballsol.sol(z)
                    balls.append(dict(C=C,tau=z*ballsol.p[0]/k,A=yy[0]/k,**{f'R{i+1}':np.exp(yy[i+2]) for i in range(4)}))
                for t in np.linspace(0,sol.t[-1],401):
                    y=sol.sol(t)
                    traces.append(dict(C=C,t=t,A=np.exp(y[4]),**{f'R{i+1}':np.exp(y[i]) for i in range(4)},P=y[5:9].sum(),H=y[9],theta=stop(t,y)-2))
    save('smooth-test.csv',rows);save('smooth-caps.csv',balls);save('smooth-traces.csv',traces)
