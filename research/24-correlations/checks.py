from model import *
from bath import bosons
from scipy.linalg import expm
from collections import Counter
def bits(x):return tuple((x>>i)&1 for i in range(7))
def joint(sign):
    return np.array([1/32 if (-1)**sum(bits(i)[1:4])==sign and (-1)**sum(bits(i)[4:])==-sign else 0 for i in range(128)])
def audit():
    zs=np.array([bits(i) for i in range(128)])
    g=8*zs[:,0]+3*zs[:,1:].sum(axis=1)
    P=joint(1);Q=joint(-1)
    for v in [P,Q]:
        assert np.all(zs.T@v==.5)
        assert np.all((zs.T*v)@zs==.25*(np.eye(7)+1))
    assert np.array_equal(np.bincount(g,weights=P),np.bincount(g,weights=Q))
    for sign,prob in [(1,P),(-1,Q)]:
        a=np.zeros((128,128))
        for i,z in enumerate(zs):
            if tuple(z[:4])==(1,0,0,0):
                j=i^15
                assert g[j]==g[i]+1
                a[i,j]=a[j,i]=coupling(12000+g[i],12000)
        U=expm(-1j*np.pi/2*a)
        T=abs(U)**2
        assert np.max(abs(T.sum(axis=1)-1))<1e-12
        assert np.max(abs(T@np.full(128,1/128)-1/128))<1e-14
        final=T@prob
        single=stats(evolve(1,sign,12000,np.array([np.pi/2])))[0,0]
        assert abs(single-final[::2].sum())<1e-12
    print('Single modes, all pairs, initial geometry, level shifts and 128-state unitary passed.')
def enumerate_three(n=3):
    # Independent computational-basis evolution without permutation reduction.
    # Spectator occupations enter only through their total.
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import expm_multiply
    words=np.array(list(product(range(16),repeat=n)))
    k=np.sum(words&1,axis=1)
    L=np.vectorize(lambda v:int(v>>1).bit_count())(words)
    j0=300
    initial_j=j0+8*k+3*L.sum(axis=1)
    indices=np.arange(len(words))
    err=[]
    for sign in [1,-1]:
        valid=np.where(np.all((-1)**L==sign,axis=1))[0]
        spec=Counter(sum(x) for x in product([1,1,1,3] if sign==1 else [0,2,2,2],repeat=n))
        # Sparse real symmetric generator on the individual bit strings.
        time=.73
        calc=np.zeros(n+1)
        for s,num in spec.items():
            r=[];c=[];v=[]
            for i in range(n):
                a=indices[words[:,i]==1];b=a^(15*16**(n-1-i))
                assert np.all(initial_j[b]==initial_j[a]+1)
                r.extend(a);c.extend(b);v.extend(coupling(initial_j[a]+3*s,j0))
            G=coo_matrix((v,(r,c)),shape=(len(words),)*2).tocsr()
            G=G+G.T
            # Exact independent averaging via disjoint support of starts.
            # For a given sign only one endpoint in each active two-state pair
            # is populated. Distinct starts have disjoint evolved supports.
            u=np.zeros(len(words));u[valid]=1/np.sqrt(len(valid))
            z=expm_multiply(-1j*time*G,u)
            calc+=np.bincount(k,weights=abs(z)**2)*num/(4**n)
        ref=evolve(n,sign,j0,np.array([time]))[0]
        err.append(np.max(abs(calc-ref)))
    print('Three-cell sparse propagation maximum discrepancy',max(err))
    assert max(err)<1e-12
def audit_ladder():
    # 16 populated configurations. M=1 has 8 unique partners, some with occupation 2.
    starts=list(product(range(2),repeat=4))
    states=sorted(set(starts+[(0,a+1,b+1,c+1) for m,a,b,c in starts if m]))
    H=np.zeros((len(states),len(states)))
    for m,a,b,c in starts:
        if not m:continue
        i=states.index((m,a,b,c));j=states.index((0,a+1,b+1,c+1))
        H[i,j]=H[j,i]=np.sqrt((a+1)*(b+1)*(c+1))
    errs=[]
    for t in [.4,np.pi/2,2.8]:
        U=expm(-1j*H*t)
        for s in [1,0,-1]:
            w=[(1+s*(-1)**(a+b+c))/16 if max(a,b,c)<=1 else 0 for m,a,b,c in states]
            prob=(abs(U)**2@w)[[m==0 for m,*_ in states]].sum()
            errs.append(abs(prob-bosons([t],'binary',s)[0][0]))
    print('Bosonic propagation maximum discrepancy',max(errs))
    assert max(errs)<1e-12
    for s in [1,0,-1]:
        ts=np.linspace(0,np.pi,101)
        a=bosons(ts,'geometric',s,36)[0];b=bosons(ts,'geometric',s,44)[0]
        assert max(abs(a-b))<1e-9
    print('Geometric occupation truncation checks passed.')
if __name__=='__main__':audit();enumerate_three();audit_ladder()
