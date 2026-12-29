"""Step 40 linear instability diagnostic for the modified quartic."""
from test_source import f0,fcrit,f1,m
from inflation import simulate
for f in [f0,fcrit,f1]:
    print('f and quartic',f,(m/f)**2,flush=True)
    for n in [301,601]:
        result=simulate(l=(m/f)**2,kmax=8000 if f>100 else 250,n=n,tol=1e-7)
        print('nodes, e-fold at Q=1, delay relative to exit, upper growing mode',n,*result[[5,6,11]],flush=True)
