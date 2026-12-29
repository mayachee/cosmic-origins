"""Conserved state-difference source only. Not full semiclassical gravity."""
from field import *
lam,a,K,x0,x3,h3=parameters()
k=np.sqrt(K)
def evolve(phi,eta=.0001,r=.2,mu=1,method='DOP853',tol=2e-11,finish=550,N=3,background=None):
    lam,a,K,x0,x3,h3=parameters() if background is None else background
    k=np.sqrt(K)
    g=cov(r,phi)
    D=cap_slope(mu,0)
    def stress(q):
        A,B,C,F=q
        v=K*quad(B,F,g)
        w=mu**2*K*quad(A,C,g)
        return eta*(v+w)/2,eta*(v-w)/2
    q0=[1/np.sqrt(2*D),0.,0.,np.sqrt(D/2)]
    rho,p=stress(q0)
    # lambda+W-X+rho=0 at rest. Share adjustment between identical low-root spheres.
    xx=x0.copy();s=1-2*a[-1]*xx[-1]
    assert np.allclose(xx[N:],xx[-1]) and np.allclose(a[N:],a[-1])
    dr=rho/(4-N)
    xx[N:]+=2*dr/(s+np.sqrt(s*s-4*a[-1]*dr))
    assert xx[-1]>0
    y0=np.r_[-.5*np.log(xx),-np.log(k),np.zeros(5),q0,0.,0.]
    def rhs(t,y):
        b=y[:4];H=y[4];h=y[5:9];u=y[9]
        A,B,C,F=y[10:14]
        rho,p=stress(y[10:14])
        X=np.exp(-2*b);theta=u+2*sum(h);L=(lam-a@X**2+(rho-p)/2)/4
        return np.r_[h,u,L+2*a*X*X-X-theta*h,L-theta*u,
                     k*B,-theta*B-k*mu*mu*A,k*F,-theta*F-k*mu*mu*C,
                     (rho+p)*np.exp(-H)/2,(h@h)*np.exp(-H)]
    def stop(t,y):return y[9]+2*sum(y[5:9])+2
    stop.terminal=True;stop.direction=-1
    sol=solve_ivp(rhs,[0,finish],y0,method=method,rtol=tol,atol=tol*.01,events=stop,dense_output=True)
    assert sol.success
    y=sol.y;X=np.exp(-2*y[:4]);h=y[5:9];H=y[9];P=h.sum(0);theta=H+2*P
    rho,p=stress(y[10:14])
    residual=(theta*theta-H*H-2*(h*h).sum(0))/2+(X-a[:,None]*X**2).sum(0)-lam-rho
    drift=P*np.exp(-y[4])+y[14]+y[15]
    diff=np.abs(np.r_[X[:,-1]-x3,h[:,-1]-([0]*N+[h3]*(4-N)),H[-1]-h3]).max()
    state='contracts' if sol.status else f'{9-2*N} growing' if diff<1.e-6 else 'unclassified'
    return dict(phi_over_pi=phi/np.pi,eta=eta,r=r,mu=mu,outcome=state,time_end=sol.t[-1],
        max_constraint_error=np.max(abs(residual)),max_integral_error=np.max(abs(drift)),terminal_distance=diff,
        initial_R4=np.exp(y0[3]),initial_nec=rho[0]+p[0],initial_rho=rho[0]),sol
if __name__=='__main__':
    rows=[];traces=[]
    for eta in [.01,.0001,.000001]:
        for phi in np.arange(-4,4)*np.pi/4:
            row,sol=evolve(phi,eta)
            rows.append(row)
            if eta==.0001 and phi in [-np.pi/2,0,np.pi/2]:
                for t in np.linspace(0,sol.t[-1],501):
                    y=sol.sol(t)
                    traces.append(dict(phi_over_pi=phi/np.pi,time=t,circle=np.exp(y[4]),**{f'R{i+1}':np.exp(y[i]) for i in range(4)},P=sum(y[5:9]),theta=y[9]+2*sum(y[5:9]),half_stress_integral=y[14],rates_integral=y[15]))
            print(eta,phi/np.pi,row['outcome'],round(row['time_end'],3),row['max_constraint_error'],flush=True)
    save('response.csv',rows);save('response-traces.csv',traces)
