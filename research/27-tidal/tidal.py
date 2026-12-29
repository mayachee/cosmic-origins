"""Step 27. Linear growing scalar in matter domination, physical radius R."""
import numpy as np
from scipy.special import spherical_jn
from scipy.integrate import quad
from scipy.optimize import brentq
import csv
def gain(y):
    return 15*spherical_jn(2,y)
def time_gain(y,A):
    if A==1:return gain(y)
    return quad(lambda u:gain(y/(1+(A**1.5-1)*u)**(2/3)),0,1,epsabs=1e-13,epsrel=2e-13)[0]
def retained(g,noise):
    return g/np.hypot(g,noise) if (g or noise) else np.nan
peak=brentq(lambda y:spherical_jn(2,y,True),2,4)
zero=brentq(gain,5,6,xtol=1e-14)
if __name__=='__main__':
    print('First maximum y, G and wavelength/R',peak,gain(peak),2*np.pi/peak)
    print('First cancellation y and wavelength/R',zero,2*np.pi/zero)
    for y in [1/128,.01,.1,1,peak,zero,7]:
        print('y, G, G averaged over doubling of a, retained with noise 0.01 (instantaneous)',y,gain(y),time_gain(y,2),retained(gain(y),.01))
    with open('response.csv','w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['y_initial','a_final_over_initial','gain','retained_noise_0.01'])
        for y in sorted([1/128,peak,zero,*np.arange(1201)/100]):
            for A in [1,1.5,2,4]:
                g=time_gain(y,A)
                w.writerow([y,A,g,retained(g,.01)])
