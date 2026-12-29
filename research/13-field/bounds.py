from field import *
from response import evolve
I,J,K=mode(1,0).y[-3:,-1]
M=np.array([[I,K],[K,J]])
rmin=.5*np.arctanh(-2*K/(I+J))
floor=2*np.sqrt(np.linalg.det(M))-I-J
print("r optimum",rmin,"lower bound",floor)
for r in [.2,rmin]:
    u,v,w=cov(r,np.pi/2)
    Y=np.array([[1+u,w],[w,1+v]])
    val=np.trace(M@(Y-np.eye(2)))
    var=2*np.trace(M@Y@M@Y)-4*np.linalg.det(M)
    assert val>=floor-1e-14 and var>=-1e-14
    if r==rmin: assert abs(floor-val)<1e-14 and abs(var)<1e-14
    print('r',r,'mean',val,'Gaussian variance',var)
    row,z=evolve(np.pi/2,r=r)
    print(row)
    assert row['outcome']=='3 growing'
# Continuation check, independent from Lorentzian ODE
with mp.workdps(35):
    errs=[]
    for mu,j in [(.25,1),(.5,4),(1.,0),(2.,1),(4.,2)]:
        h=mp.mpf('.5')+mp.sqrt(mp.mpf('.25')-mp.mpf(mu)**2)
        F=lambda w:mp.hyp2f1(h,1-h,j+1,(1-w)/2)
        sol=mode(mu,j)
        for t in [.1,.5,1.,2.,4.,8.]:
            w=mp.j*mp.sinh(t)
            u=((1-w)/(1+w))**(mp.mpf(j)/2)*F(w)/(mp.sqrt(2*cap_slope(mu,j))*F(0))
            f,df,g,dg=sol.sol(t)[:4]
            errs.append(abs(complex(u)-(f-1j*g)))
    print('max difference for 30 analytic continuation checks',max(errs))
    assert max(errs)<1e-10
