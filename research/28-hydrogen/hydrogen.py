"""Hydrogen spin alignment. Times in Julian years, rates per Julian year."""
import numpy as np
import csv
A=2.85e-15*31557600
TSTAR=.068
T0=2.725
def model(z=50,eps=1e-5,mixing=0):
    n=1/np.expm1(TSTAR/(T0*(1+z)))
    tau=1/(A*(1+n)*(1+mixing))
    D=2*A*n*eps*tau/(5*(1+4*n))
    return n,tau,D

def curve(h,tau,T):
    # h>0 corresponds to the past. Return C/D for both directions.
    u=np.asarray(h)/tau
    q=tau/T
    future=np.exp(-q*u)/(1+q)
    # stable evaluation near q=1
    if q==1:
        past=np.exp(-u)*(.5+u)
    elif q<1:
        past=np.exp(-q*u)*(-np.expm1(-(1-q)*u))/(1-q)+np.exp(-u)/(1+q)
    else:
        past=np.exp(-u)*(-np.expm1(-(q-1)*u))/(q-1)+np.exp(-u)/(1+q)
    return past,future

def peak(tau,T):
    q=tau/T
    return tau/2 if q==1 else tau*np.log1p((q-1)/2)/(q-1)

if __name__=='__main__':
    n,tau,D=model()
    T=10000
    h=peak(tau,T)
    print('n, tau, half-life, alignment under sustained pattern',n,tau,tau*np.log(2),D)
    print('strongest correlation at past lag',h)
    for lag in [0,h,5000,10000,20000]:
        p,f=curve(lag,tau,T)
        print('lag, past, future in parts per billion, ratio',lag,p*D*1e9,f*D*1e9,p/f)
    with open('alignment.csv','w',newline='') as file:
        w=csv.writer(file)
        w.writerow(['z','mixing','source_correlation_yr','lag_yr','tau_yr','peak_lag_yr','past_per_billion','future_per_billion'])
        for z in [30,50,75,100]:
            for m in [0,1,4]:
                n,tau,D=model(z,mixing=m)
                for T in [1000,5000,10000,50000]:
                    for h in range(0,30001,250):
                        p,f=curve(h,tau,T)
                        w.writerow([z,m,T,h,tau,peak(tau,T),D*p*1e9,D*f*1e9])
    # Ideal independent-atom sample size for a specified common pattern history.
    # Treat the conditional mean at 5000 years as a fixed benchmark imbalance.
    n,tau,D=model()
    imbalance=curve(5000,tau,10000)[0]*D
    var=2*n/(1+4*n)-imbalance**2
    print('Ideal fixed imbalance, variance, atom counts for S/N=1 and 5',imbalance,var,var/imbalance**2,25*var/imbalance**2)
