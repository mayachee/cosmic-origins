"""Step 30. Dimensionless densities in present critical units. x=a/a0."""
from math import sqrt,log,log10,exp
from scipy.optimize import brentq
import numpy as np
import csv
M,R,GAMMA=.315,9.2e-5,5.45e-5
def limits(x,K):
    # Separate upper bounds. They cannot both be saturated.
    return 2*K*x/(3*M),(K*x*x/(2*GAMMA))**.75
def components(x,K,r):
    # Return constant vacuum, variable vacuum and non-vacuum energy densities.
    V0=1+K-M*(1+r**3)-R*(1+r**4)
    Vs,us=[],[]
    for n,omega in [(3,M),(4,R)]:
        c=omega*(1+r**n)**2
        Vs.append(c*r**n/(x**n+r**n)**2)
        us.append(c*x**n/(x**n+r**n)**2)
    return V0,Vs[0],Vs[1],us[0],us[1]
def F(x,K,r):
    return sum(components(x,K,r))
def root(K,r):
    return exp(brentq(lambda l:2*l+log(F(exp(l),K,r))-log(K),log(r)-40,log(r),xtol=1e-14))
def matter(x,r):return ((x**3*(1+r**3))/(x**3+r**3))**2
def entropy(x,r):return ((x**4*(1+r**4))/(x**4+r**4))**1.5
def sound(x,n,r):return -1+n/3-2*n/3/(1+(x/r)**n)
def diagnostics(K,r):
    x=root(K,r)
    _,_,_,m,rad=components(x,K,r)
    dotHnorm=1-x*x*(1.5*m+2*rad)/K
    return [K,r,x,log(r/x),dotHnorm,matter(x,r),entropy(x,r),*limits(x,K),sound(x,3,r),sound(x,4,r)]
if __name__=='__main__':
    print('Limits at x=1e-4 K=.001',limits(1e-4,.001))
    print('Matter shortfall factor',1/limits(1e-4,.001)[0])
    print('Photon-only minimum x if adiabatic',sqrt(2*GAMMA/.001))
    print('Simple pure radiation bounce, q=.6, scaled radius at bounce',sqrt(.8))
    print('Synthetic model reference values')
    names=['K','transition_r','x_b','ln_r_over_xb','dotH_over_K_H0sq_xb_minus2','f_m','S_gamma_ratio','matter_cap','entropy_cap','ca2_dust_sector','ca2_radiation_sector']
    for k,v in zip(names,diagnostics(.001,1e-6)):print(k,v)
    with open('solutions.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(names)
        for k in [.0001,.0005,.001,.002,.005,.01]:
            for j in range(40,121):
                w.writerow(diagnostics(k,10**(-j/10)))
    with open('bounds.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['K','x','matter_cap','entropy_cap'])
        for k in [.0001,.0005,.001,.002,.005,.01]:
            for j in range(0,301):
                x=10**(-j/10)
                w.writerow([k,x,*limits(x,k)])
