"""Thermal CP breaking with adiabatic tracking. Temperatures in GeV."""
from pathlib import Path
from math import pi, sqrt, isclose
import numpy as np
from scipy.optimize import brentq
from scipy.interpolate import PchipInterpolator
from numpy.polynomial.legendre import leggauss
import matplotlib.pyplot as plt
import csv

base = Path(__file__).resolve().parent
u, _, temp, _, _, _ = np.loadtxt(base.parent/'33-reheating'/'history.csv',
                                 delimiter=',', skiprows=1).T
target = 8.698176765131204e-11 / ((28/79)*7.043986377677955e-7)
C = 3/(32*pi)*0.1  # M1/M2 = 0.1
g = 0.40
h = k = g/sqrt(2)  # benchmark with a maximal zero-temperature phase factor
peak = 2*C*h*k

def minimum(T, Tc):
    return np.sqrt(np.maximum(0., 1. - (T/Tc)**2))

def rule(order, stride=1):
    # Integrate over log u in each data interval. The fractional weight
    # of decays is exp(-u) du because the comoving parent count decays.
    z = np.log(u[::stride])
    interp = PchipInterpolator(z, temp[::stride])
    nodes, weights = leggauss(order)
    dz = np.diff(z)[:,None]/2
    logtime = z[:-1,None] + dz*(1+nodes)
    time = np.exp(logtime)
    w = (dz * weights * time * np.exp(-time)).ravel()
    t = interp(logtime).ravel()
    assert abs(w.sum()-1) < 2e-10
    return lambda tc: float(np.sum(w * minimum(t,tc)))

def threshold(integral):
    return brentq(lambda tc: peak*integral(tc)/target-1,1e4,1e8)

def run():
    calc = rule(48)
    tc0 = threshold(calc)
    print('Required bias',target,'maximum cold magnitude',peak)
    print('Peak bath T in grid (GeV)',temp.max())
    print('Minimum Tc for coherent branch at g=.40 (GeV)', tc0)
    for order, stride in [(24,1),(96,1),(48,2)]:
        alt = threshold(rule(order,stride))
        print('order, stride, critical T, relative shift',order,stride,alt,alt/tc0-1)
        assert abs(alt/tc0-1) < 0.001
    assert isclose(peak*calc(tc0),target,rel_tol=1e-8)
    for T in [0,0.7,1,2]:
        s = minimum(T,1.)
        assert np.isclose(s*(s*s+T*T-1),0)
        assert 3*s*s+T*T-1 >= -1e-12
        plus,minus = h+1j*k*s,h-1j*k*s
        assert np.isclose((plus**2).imag,2*h*k*s)
        assert np.isclose((plus**2).imag,-(minus**2).imag)
    samples = [1e5,5e5,1e6,tc0,2e6,1e7,1e8]
    print('Tc (GeV), retained fraction, maximum target coverage, required share of absolute source weight on favored branch')
    for tc in samples:
        A = calc(tc)
        coverage = A*peak/target
        print(tc,A,coverage,(1+1/coverage)/2 if coverage>=1-1e-10 else 'unreachable')
    print('PASS. Symmetry, stationary points, decay normalization, threshold and stability checks.')
    tcs=np.geomspace(1e5,1e8,241)
    retention=np.array([calc(t) for t in tcs])
    assert np.all(np.diff(retention)>=0) and np.all(retention<=1)
    with (base/'thermal-scan.csv').open('w',newline='') as f:
        w=csv.writer(f)
        w.writerow(['Tc_GeV','source_retained','abs_epsilon_one_branch','fraction_of_target_one_branch','fraction_of_target_balanced_branches'])
        w.writerows(zip(tcs,retention,peak*retention,peak*retention/target,np.zeros(len(tcs))))
    plot(tcs,retention,tc0)

def plot(tcs,retention,tc0):
    bg,fg,soft,teal,amber,pink='#0A1526','#FAFCFF','#C2D0DF','#46E5DC','#FFC46F','#FF95AB'
    plt.rcParams.update({'font.size':12,'text.color':fg,'axes.labelcolor':soft,'xtick.color':soft,'ytick.color':soft,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#506780'})
    fig=plt.figure(figsize=(10,8.25),facecolor=bg)
    def label(y,s,size,col=fg,bold=True):
        fig.text(.055,y,s,fontsize=size,color=col,weight='bold' if bold else 'normal')
    label(.94,'COSMIC ORIGINS    /    36      •      HYPOTHETICAL MODEL',12,teal)
    label(.865,'Two vacua, opposite signs',27)
    label(.809,'A cooling field can favor matter or antimatter with exactly the same energy.',14,soft,False)
    ax=fig.add_axes([.11,.535,.78,.225],facecolor=bg)
    s=np.linspace(-1.49,1.49,500)
    ax.plot(s,(s*s-1)**2,color=teal,lw=3.5)
    ax.set(xlim=(-1.5,1.5),ylim=(-.14,1.62),xticks=[-1,0,1],xticklabels=['−1','0','+1'],yticks=[0,1],ylabel='Cold potential')
    ax.axhline(0,ls=':',color=soft,lw=1)
    for pos,color,title in [(-1,amber,'Matter excess'),(1,pink,'Antimatter excess')]:
        ax.scatter(pos,0,color=color,s=80,zorder=5)
        ax.text(pos,1.27,title,ha='center',color=color,weight='bold')
    ax.text(0,.4,'Field value  S / f',ha='center',color=soft)
    label(.44,'How much bias survives the hot phase?',18)
    bx=fig.add_axes([.14,.163,.77,.225],facecolor=bg)
    bx.semilogx(tcs,100*retention*peak/target,color=teal,lw=3)
    bx.axhline(100,ls='--',c=fg,lw=1)
    bx.scatter(tc0,100,color=amber,s=65,zorder=4)
    bx.text(1.08e5,110,'Target',color=fg)
    bx.text(tc0*1.25,65,'Threshold near %.2f million GeV'%(tc0/1e6),color=amber,weight='bold')
    bx.set(xlim=(1e5,1e8),ylim=(0,151),yticks=[0,50,100,150],yticklabels=['0%','50%','100%','150%'],xlabel='Temperature of symmetry breaking (GeV)')
    bx.minorticks_off()
    label(.032,'One coherent branch, g = 0.40, M₂ = 10 M₁. Equal contributions from both branches cancel.',11.8,soft,False)
    fig.savefig(base/'vacuum.png',dpi=155)
    plt.close(fig)

if __name__=='__main__':
    run()
