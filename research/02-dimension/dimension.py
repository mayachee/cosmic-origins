"""Exact degree optimum and numerical tests of three periodic graph families."""
from pathlib import Path
import csv
import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import connected_components, breadth_first_order

OUT=Path(__file__).resolve().parent
J,U=11,1
def energy(k,r=J/U):
    return (k*(k-1)-r*k)/2

def generate(s,d):
    n=s**6
    L=s**(6//d)
    sites=np.arange(n,dtype=np.int32).reshape((L,)*d)
    shifts={1:[(1,),(3,),(5,)],2:[(1,0),(0,1),(1,2)],3:[(1,0,0),(0,1,0),(0,0,1)]}[d]
    other=np.stack([np.roll(sites,tuple(sign*a for a in v),axis=tuple(range(d))).ravel()
                    for sign in (1,-1) for v in shifts],axis=1)
    assert not np.any(np.diff(np.sort(other,axis=1),axis=1)==0)
    graph=csr_matrix((np.ones(n*6,dtype=np.int8),other.ravel(),np.arange(0,6*n+1,6,dtype=np.int32)),shape=(n,n))
    graph.sort_indices()
    assert graph.diagonal().sum()==0 and (graph!=graph.T).nnz==0
    # Even side lengths and odd parity shifts imply bipartiteness.
    parity=np.zeros(sites.shape,dtype=np.int8)
    for x in np.indices(sites.shape,sparse=True):
        parity^=(x%2).astype(np.int8)
    assert (parity.ravel()[other]!=parity.ravel()[:,None]).all()
    return graph,L

def ball_counts(G):
    order,prev=breadth_first_order(G,0,directed=False,return_predecessors=True)
    assert len(order)==G.shape[0]
    dist=np.zeros(G.shape[0],dtype=int)
    for x in order[1:]:
        dist[x]=dist[prev[x]]+1
    return np.cumsum(np.bincount(dist))

def save(name,rows):
    with (OUT/name).open('w',newline='') as out:
        w=csv.DictWriter(out,fieldnames=list(rows[0]))
        w.writeheader()
        w.writerows(rows)

def main():
    # One Bell pair on two independent endpoint qubits.
    bell=np.array([1,0,0,1])/np.sqrt(2)
    P=np.outer(bell,bell)
    assert np.allclose(np.linalg.eigvalsh(-J*P),[-J,0,0,0])
    assert np.allclose(np.trace(P.reshape(2,2,2,2),axis1=0,axis2=2),np.eye(2)/2)
    for ratio in (10.01,11,11.99):
        assert min(range(30),key=lambda k:energy(k,ratio))==6
    assert energy(5,10)==energy(6,10) and energy(6,12)==energy(7,12)
    rows=[]; cuts=[]; growth=[]
    for s in (4,6,8):
        for d in (1,2,3):
            G,L=generate(s,d)
            n=s**6
            assert connected_components(G,directed=False,return_labels=False)==1
            assert G.nnz==6*n and np.all(np.diff(G.indptr)==6)
            e=U*15*n-J*G.nnz//2
            assert e==-18*n
            B=ball_counts(G)
            assert B[0]==1 and B[1]==7 and B[-1]==n
            for radius in range(min(33,len(B))):
                growth.append(dict(nodes=n,dimension=d,radius=radius,reachable=B[radius]))
            row=dict(nodes=n,dimension=d,period=L,degree=6,edges=G.nnz//2,energy_per_point=e/n,
                     single_point_entropy_bits=6,links_to_farthest=len(B)-1,
                     within_3=B[3],within_6=B[6],within_12=B[12],
                     doubling_6_to_12=np.log2(B[12]/B[6]))
            rows.append(row)
            print(n,d,e/n,B[3],B[6],B[12],round(row['doubling_6_to_12'],4))
            for width in (6,8,10):
                block=np.arange(n).reshape((L,)*d)[(slice(width),)*d].ravel()
                crossing=6*len(block)-G[block][:,block].nnz
                exact={1:18,2:10*width-4,3:6*width**2}[d]
                assert crossing==exact
                cuts.append(dict(nodes=n,dimension=d,width=width,points=len(block),entropy_bits=crossing))
    save('networks.csv',rows)
    save('growth.csv',growth)
    save('entropy.csv',cuts)
    print('Nine connected graphs, 27 cuts and Bell-pair tests passed.')
if __name__=='__main__':
    main()
