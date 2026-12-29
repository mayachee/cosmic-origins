from grid import *
import csv
with open(root/'timing.csv','w',newline='') as f:
    w=csv.writer(f,lineterminator='\n')
    w.writerow(['r']+header.split(','))
    for r in [1.001,1.10,1.20]:
        rows=[trial(seed,r=r) for seed in range(90000,90064)]
        for row in rows:w.writerow([r,*row])
        a=np.array(rows)
        print('r, m0/H, bifurcation, onset, uniform at N=6 out of 64, worst adjusted energy',r,8*sqrt(r**2-1),*simulate(r=r)[4:6],sum(np.isin(a[:,11],[0,1])),max(a[:,13]),flush=True)
