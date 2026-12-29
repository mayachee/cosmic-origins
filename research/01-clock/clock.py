"""Finite quantum history on a superposition of labelled graphs."""
from itertools import combinations, permutations
from math import factorial, comb
from pathlib import Path
import csv
import numpy as np

ROOT = Path(__file__).resolve().parent
N = 6
edges = list(combinations(range(N),2))
def graphs():
    rings,degree_only = [],0
    for mask in range(1<<len(edges)):
        adj=[set() for i in range(N)]
        for j,(u,v) in enumerate(edges):
            if mask>>j & 1:
                adj[u].add(v)
                adj[v].add(u)
        if any(len(nb)!=2 for nb in adj):
            continue
        degree_only += 1
        if any(adj[u]&adj[v] for u,v in edges if v in adj[u]):
            continue
        rings.append(adj)
    assert degree_only==70 and len(rings)==60
    return rings

def distance(adj,goal):
    seen={0}
    for i in range(N):
        if goal in seen:
            return i
        seen |= set().union(*(adj[node] for node in seen))
    raise ValueError("Disconnected graph")

def histories(rings):
    # On the valid graph sector, label each allowed directed edge as a walker state.
    rows=[(j,a,b) for j,adj in enumerate(rings) for a in range(N) for b in sorted(adj[a])]
    idx={row:i for i,row in enumerate(rows)}
    forward=[]
    for j,a,b in rows:
        c,=rings[j][b]-{a}
        forward.append(idx[j,b,c])
    assert sorted(forward)==list(range(len(rows)))
    inv=np.argsort(forward)
    start=np.array([int(b==0) for j,a,b in rows],dtype=float)
    start/=np.linalg.norm(start)
    psi=np.empty((N,len(rows)))
    psi[0]=start/np.sqrt(N)
    for t in range(1,N):
        psi[t]=psi[t-1,inv]
    shifted=np.roll(psi[:,inv],1,axis=0)
    backward=np.roll(psi[:,forward],-1,axis=0)
    assert np.allclose(psi,shifted)
    assert np.isclose(np.linalg.norm(psi),1)
    assert np.allclose(psi@psi.T,np.eye(N)/N)
    assert np.count_nonzero(psi)==720
    residual=np.linalg.norm(2*psi-shifted-backward)
    assert residual<1e-13
    print('Graphs checked, degree-only, rings:',2**len(edges),70,len(rings))
    print('Joint basis dimension on rings, nonzero terms:',psi.size,np.count_nonzero(psi))
    print('Norm, constraint residual:',np.linalg.norm(psi),residual)
    print('Coherent shift expectation, fully dephased expectation:',np.sum(psi*shifted),0)
    # Project onto the +1 eigenspace of the simultaneous shift.
    # Check on a coherent state and each occupied basis vector via six-step orbits.
    assert np.array_equal(np.linalg.matrix_power(np.eye(N,dtype=int)[[5,0,1,2,3,4]],6),np.eye(N))
    jump=np.arange(len(rows))
    for _ in range(6):
        jump=np.asarray(forward)[jump]
    assert np.array_equal(jump,np.arange(len(rows)))
    proj=np.zeros_like(psi)
    term=psi.copy()
    for _ in range(6):
        proj+=term/6
        term=np.roll(term[:,inv],1,axis=0)
    assert np.isclose(np.vdot(psi,proj),1)
    basis=np.zeros_like(psi)
    basis[0,0]=1
    term=basis.copy()
    classic=0.
    for _ in range(6):
        classic+=np.vdot(basis,term)/6
        term=np.roll(term[:,inv],1,axis=0)
    print("Shift projector, coherent and dephased probabilities:",np.vdot(psi,proj),classic)
    assert np.isclose(classic,1/6)
    # The cyclic shift has no diagonal entries because it changes the clock reading.
    d=np.array([distance(rings[j],b) for j,a,b in rows])
    names=np.array([b for j,a,b in rows])
    saved=[]
    for t in range(N):
        prob=psi[t]**2
        prob/=prob.sum()
        p=np.bincount(d,weights=prob,minlength=4)
        label=np.bincount(names,weights=prob,minlength=N)
        assert np.allclose(p,np.eye(4)[min(t,N-t)])
        assert np.allclose(label, [1,0,0,0,0,0] if t==0 else [0,.2,.2,.2,.2,.2])
        saved.append([t,*np.round(p,12),*np.round(label,12)])
    with (ROOT/'clock.csv').open('w',newline='') as file:
        csv.writer(file).writerows([['tick','P_d0','P_d1','P_d2','P_d3',*'ABCDEF'],*saved])
    print('Distances:',[int(np.argmax(r[1:5])) for r in saved])

def count(nmax):
    # Exact labelled count by size of the cycle containing A.
    a=[1]+[0]*nmax
    out=[]
    for n in range(4,nmax+1):
        a[n]=sum(comb(n-1,k-1)*(factorial(k-1)//2)*a[n-k] for k in range(4,n+1))
        connected=factorial(n-1)//2
        out.append([n,connected,a[n]-connected,a[n],connected/a[n]])
    assert a[6]==60 and a[8]==2835
    # Cross-check eight nodes by generating distinct edge sets of one ring or two squares.
    def cycle(seq):
        return frozenset(tuple(sorted((u,v))) for u,v in zip(seq,seq[1:]+seq[:1]))
    large={cycle((0,)+p) for p in permutations(range(1,8))}
    small={cycle((0,)+p[:3])|cycle(p[3:]) for p in permutations(range(1,8))}
    assert len(large)==2520 and len(small)==315 and large.isdisjoint(small)
    with (ROOT/'scaling.csv').open('w',newline='') as file:
        csv.writer(file).writerows([['nodes','single_ring','multiple_rings','total','connected_fraction'],*out])
    for row in out:
        if row[0] in [6,8,12,20,50,100,200]:
            print(f'{row[0]} nodes, connected fraction {row[-1]:.6%}')
    return out

if __name__=='__main__':
    histories(graphs())
    count(200)
