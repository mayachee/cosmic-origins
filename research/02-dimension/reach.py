"""Stress test for a bonus rewarding distinct sites within two steps."""
from dimension import np,save,generate,ball_counts,csr_matrix,connected_components,energy

def ladder(n):
    # A_i and B_i form cell i of a periodic strip with two rows.
    m=n//2
    shifts=np.array([0,1,4,10,12,17])
    signed={int(x-y) for x in shifts for y in shifts if x!=y}
    assert len(signed)==30 and m>34
    i=np.arange(m,dtype=np.int32).reshape(-1,1)
    nbr=np.concatenate([m+(i+shifts)%m,(i-shifts)%m]).astype(np.int32)
    graph=csr_matrix((np.ones(6*n,dtype=np.int8),nbr.ravel(),np.arange(0,6*n+1,6,dtype=np.int32)),shape=(n,n))
    graph.sort_indices()
    assert (graph!=graph.T).nnz==0 and graph.nnz==6*n
    assert connected_components(graph,directed=False,return_labels=False)==1
    return graph

def main():
    rows=[]
    for s in [4,6,8]:
        for d,shape in enumerate(['Line','Sheet','Cubic grid','Two-row strip'],1):
            G=generate(s,d)[0] if d<=3 else ladder(s**6)
            B=ball_counts(G)
            if d==4:
                assert B[2]==37 and B[1]==7
                assert all(B[r]<=2*(34*r+1) for r in range(len(B)))
            rows.append(dict(nodes=s**6,shape=shape,energy_per_point=energy(6),
                             ball_1=B[1],ball_2=B[2],ball_6=B[6],ball_12=B[12],
                             energy_with_bonus_per_point=energy(6)-.1*B[2]))
            print(s**6,shape,'within 2, 6, 12:',B[2],B[6],B[12])
    save('reach.csv',rows)
if __name__=='__main__':
    main()
