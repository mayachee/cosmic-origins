from response import evolve
from field import *
lam,_,Kref,*_=parameters()
def variant(ns,N):
    a=(np.asarray(ns)/3)**2
    signs=np.array([1]*N+[-1]*(4-N))
    def root(b,limit):
        def x(L):return (1+signs[:len(b)]*np.sqrt(np.maximum(1-8*b*L,0)))/(4*b)
        L=brentq(lambda L:4*L+b@x(L)**2-lam,0,limit,xtol=1e-17)
        return L,x(L)
    K,x0=root(a,1/(8*a.max()))
    L,x=root(a[:N],.1/a[:N].max()) if N else (lam/4,[])
    H=np.sqrt(L/(9-2*N))
    bg=lam,a,K,x0,np.r_[x,np.zeros(4-N)],H
    mu=np.sqrt(Kref/K)
    row,z=evolve(np.pi/2,mu=mu,N=N,background=bg)
    row.update(flux=' '.join(map(str,ns)),N=N,K=K,rate_target=H,weighted_integral=signal(mode(mu,0),0,.2,np.pi/2,36)[1])
    print(ns,mu,row['weighted_integral'],row['outcome'],row['terminal_distance'],row['max_constraint_error'],flush=True)
    return row
if __name__=='__main__':
    save('variants.csv',[variant(ns,N) for ns,N in [([2,4,6,8],3),([2,4,5,5],2),([2,3,3,3],1),([2,2,2,2],0)]])
    rows=[]
    for p in [-np.pi/2,0,np.pi/2]:
        a,z=evolve(p)
        b,w=evolve(p,method='RK45',tol=5e-12)
        assert a['outcome']==b['outcome'] and abs(a['time_end']-b['time_end'])<1e-4
        test=np.linspace(0,min(z.t[-1],w.t[-1]),1001)
        err=abs(z.sol(test)[:10]-w.sol(test)[:10]).max()
        print('RK45 vs DOP853 peak geometry difference',p/np.pi,err)
        rows.append(dict(phi_over_pi=p/np.pi,outcome=b['outcome'],dt=abs(a['time_end']-b['time_end']),max_logradius_or_rate_diff=err))
    save('crosscheck.csv',rows)
