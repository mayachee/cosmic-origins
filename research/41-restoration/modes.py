"""Free massive fluctuations about a single settled minimum in de Sitter space."""
from heat import *
from scipy.integrate import simpson
def variance(qstart,mu2=128.,points=2001):
    # w = sqrt(2 k^3)/H * delta S_k / q^(3/2), q=k/(aH).
    # Start in a leading adiabatic positive-frequency state at qstart.
    freq=sqrt(qstart*qstart+mu2-2.25)
    init=1/sqrt(freq)
    def rhs(n,v):
        return v[1],-(exp(-2*n)+mu2-2.25)*v[0]
    n=np.linspace(0.,46.55831900718434-6,points)
    sol=solve_ivp(rhs,[-log(qstart),n[-1]],[init+0j,(qstart**2/(2*freq**2)-1j*freq)*init],
        method='DOP853',rtol=1e-10,atol=1.e-12,t_eval=n)
    assert sol.success
    w,p=sol.y
    wr=np.max(abs((w*np.conjugate(p)).imag-1))
    assert wr<2.e-7
    integrand=np.exp(-3*n)*np.abs(w)**2
    return bg.HI/(2*pi)*sqrt(simpson(integrand,x=n)),wr
if __name__=='__main__':
    for start in [50.,100.,200.,400.]:
        rms,wr=variance(start)
        print('qstart, RMS in GeV, RMS/f, max Wronskian error',start,rms,rms/f,wr)
    # m^2/H^2 at the instantaneous minimum at Step 40 time N=6
    print('Frozen early-minimum comparison',variance(200.,128*(1-1.1**2*exp(-3)))[0])
    print('Adiabatic heavy-mass check',bg.HI/(2*pi)*sqrt(1/(3*sqrt(128-2.25))))
