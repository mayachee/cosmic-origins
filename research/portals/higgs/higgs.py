"""One-loop photon mixing for three dark Higgs examples. Masses in GeV."""
import csv
from math import sqrt, pi, atanh, tanh, expm1, log1p, isclose
from pathlib import Path
import numpy as np
from scipy.integrate import quad
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = Path(__file__).resolve().parent
A = 1/137.036
E = sqrt(4*pi*A)
G, MV, M, LAM, TARGET = .11558491370940188, 1., 2000., 10000., 3.6e-6
V, C = MV/G, E*G/(6*pi**2)
MU = 2.513*.93827/(2.513+.93827)
K = 4*A*MU**2*(18/40)**2*.389379e-27

def sigma(eps, g=G, mv=MV):
    return K*(g*eps/mv**2)**2

def eft(c=1., g=G, mv=MV):
    gap = abs(c)*(mv/g)**2/LAM
    eps = E*g/(3*pi**2)*atanh(gap/(2*M))
    return gap, eps, sigma(eps, g, mv)

def loop(matrix, charges):
    """Equal electric charges, positive real symmetric mass matrix."""
    masses, U = np.linalg.eigh(matrix)
    assert min(masses)>0
    weights = np.diag(U.T @ np.diag(charges) @ U)
    assert abs(sum(weights)) < 1e-14
    return abs(C*np.dot(weights, np.log(masses/M))), weights, masses

def third(y, n):
    x = y*V/sqrt(2)
    return loop([[M,0,x],[0,M,0],[x,0,n]], [1,-1,0])[0]

def integral(y, n):
    # Resolvent identity with s = M/(M+t). Integrate on a finite interval.
    z = (y*V/M)**2/2
    return C*quad(lambda s:z*s/(1+(n/M-1)*s-z*s*s),0,1,
                  epsabs=1e-19, epsrel=1e-12)[0]

def bound(y):
    return -C/2*log1p(-.5*(y*V/M)**2)

def chart():
    n = np.geomspace(M, 50000, 150)
    fig, ax = plt.subplots(figsize=(9,5.1),dpi=180)
    fig.subplots_adjust(left=.13,right=.94,bottom=.21,top=.76)
    ink, teal, orange = '#162e48','#00776a','#ad4626'
    fig.text(.058,.903,"How much mixing can one extra particle produce?",fontsize=17,weight='bold',color=ink)
    fig.text(.058,.836,"One-loop model  •  Dark Higgs coupling y = 1  •  Two original masses fixed at 2 TeV",fontsize=10.5,color=ink)
    ax.set(xscale='log',yscale='log',xlim=(1.9,53),ylim=(1e-10,1.9e-5))
    ax.set_xticks([2,5,10,20,50],labels=['2','5','10','20','50'])
    ax.set_yticks(10.**np.arange(-10,-4))
    ax.minorticks_off()
    ax.grid(axis='y',color='#dfe7ee',lw=.8)
    ax.tick_params(length=0,pad=7,colors=ink)
    ax.spines[:].set_visible(False)
    ax.set_xlabel('Mass parameter of the extra particle (TeV)',labelpad=9,color=ink)
    ax.set_ylabel(r'Photon mixing  $|\epsilon|$',labelpad=6,color=ink)
    ax.axhline(TARGET,color=orange,lw=1.9,ls='--')
    ax.text(2.07,TARGET*1.36,r'Earlier assumption   $3.60\times10^{-6}$',color=orange,fontsize=10.5,weight='bold')
    ax.plot(n/1000,[third(1,t) for t in n],color=teal,lw=2.8)
    ax.scatter([2],[bound(1)],s=42,color=teal,zorder=3)
    ax.text(2.07,bound(1)*1.47,r'Maximum   $2.77\times10^{-9}$',color=teal,fontsize=10.5,weight='bold')
    fig.text(.058,.026,'Logarithmic axes. The dashed line is a comparison value. No measurements are shown.',fontsize=9,color='#465971')
    fig.savefig(OUT/'higgs-mixing.png')
    plt.close(fig)

def main():
    delta = V/(2*sqrt(2))
    eps0,w,m = loop([[M,delta],[delta,M]],[1,-1])
    assert max(abs(w))<1e-14 and eps0<1e-18 and isclose(m[1]-m[0],2*delta)
    gap,eps,sig=eft()
    need=2*M*tanh(TARGET/(2*C))
    assert isclose(eft(need/gap)[1],TARGET,rel_tol=1e-13)
    approx = K*(E/(6*pi**2*M*LAM))**2
    for g in [.06,G,.2]:
        for mv in [.5,1.,2.]:
            assert abs(eft(1,g,mv)[2]/approx-1)<1e-9
    ymin=sqrt(2)*M/V*sqrt(-expm1(-2*TARGET/C))
    assert isclose(third(ymin,M),TARGET,rel_tol=1e-11)
    checks=[]
    for y in [.5,1.,2.,3.]:
        last=float('inf')
        for n in np.geomspace(M,50000,101):
            mix=third(y,n)
            ref=integral(y,n)
            assert mix<last and mix<=bound(y)*(1+1e-8)
            last=mix
            checks.append((y,n,mix,ref,abs(mix/ref-1),sigma(mix)))
    error=max(row[-2] for row in checks)
    assert error<1e-7
    with (OUT/'scan.csv').open('w',newline='') as f:
        writer=csv.writer(f)
        writer.writerow(['y','N_GeV','epsilon_eigen','epsilon_integral','relative_difference','argon_cm2_per_nucleon'])
        writer.writerows(checks)
    lines=dict(v_charge1_GeV=V,charge2_gap_y1_GeV=2*delta,charge2_numerical_residual=eps0,
               eft_gap_GeV=gap,eft_epsilon=eps,eft_sigma_cm2=sig,eft_leading_cm2=approx,
               target_sigma_cm2=sigma(TARGET),target_to_eft_sigma=sigma(TARGET)/sig,
               required_gap_GeV=need,required_c=need/gap,
               third_max_y1=bound(1),third_max_sigma_y1_cm2=sigma(bound(1)),
               third_target_to_max_mix_y1=TARGET/bound(1),third_y1_N10000=third(1,LAM),
               third_ymin_formal=ymin,loop_parameter=ymin**2/(16*pi**2),
               rows=len(checks),largest_relative_error=error)
    txt=''.join(f'{k} = {v:.12g}\n' for k,v in lines.items())
    (OUT/'results.txt').write_text(txt)
    print(txt)
    chart()

if __name__ == '__main__':
    main()
