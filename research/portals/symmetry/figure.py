"""Draw a slice of the classical potential and compare scalar coefficients."""
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from symmetry import heavy, F, LAMBDA_S, V
from radiative import fit, estimate,M
ink='#162c47'
muted='#425d74'
teal='#00776D'
violet='#6946AD'
amber='#BB5228'
mpl.rcParams.update({'font.family':'DejaVu Sans','text.color':ink,'axes.labelcolor':ink,
                     'xtick.color':muted,'ytick.color':muted,'axes.spines.top':False,
                     'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False})
fig=plt.figure(figsize=(9,8.1),dpi=170)
fig.text(.066,.946,'COSMIC ORIGINS     /     SPONTANEOUS SYMMETRY BREAKING',fontsize=10,weight='bold',color=teal)
fig.text(.065,.884,'One symmetric law, two possible outcomes',fontsize=22,weight='bold')
fig.text(.066,.842,'The vacuum picks which particle keeps the extra interaction at low energy.',fontsize=12,color=muted)
ax=fig.add_axes([.085,.553,.83,.166])
theta=np.linspace(0,np.pi/2,501)
energy=(1+2*(V/F)**2)*np.sin(2*theta)**2/8
ax.plot(theta,energy,color=ink,lw=2.7)
ax.fill_between(theta,0,energy,color='#e7eff6')
ax.set(xlim=(-.035,np.pi/2+.035),ylim=(-.008,.15),xticks=[],yticks=[])
ax.text(np.pi/4,.141,'Equal field strengths',ha='center',fontsize=11,color=muted)
ax.text(0,.085,'Higher energy ↑',color=muted,fontsize=10)
eps=1e6*estimate(fit(F/M),F/M)[3]
for x,c,s,label in [(0,teal,1,'A'),(np.pi/2,violet,-1,'B')]:
    ax.scatter([x],[0],color=c,s=84,zorder=4,edgecolor='white')
    align='left' if not x else 'right'
    ax.text(x,-.032,'Branch '+label+'   •   ε = '+('+' if s==1 else '−')+f'{eps:.1f} × 10⁻⁶',ha=align,fontsize=12,weight='bold',color=c)
fig.text(.066,.448,'The two branches give equal scattering rates when the rate depends only on ε².',fontsize=11,color=muted)
fig.add_artist(mpl.lines.Line2D([.065,.925],[.411,.411],transform=fig.transFigure,color='#d2dce3'))
fig.text(.066,.354,'The difficulty is keeping the light field light',fontsize=17,weight='bold')
fig.text(.066,.313,'Magnitude of the scalar mass-squared coefficient in GeV²  ·  logarithmic scale',fontsize=10.5,color=muted)
ax2=fig.add_axes([.09,.158,.82,.113])
a,b,r=heavy(F)
ax2.set_xscale('log')
ax2.set(xlim=(1,1e10),ylim=(-.5,1.5),yticks=[],xticks=[1,1e2,1e4,1e6,1e8,1e10])
ax2.tick_params(axis='both',which='both',length=0,labelsize=10)
ax2.grid(axis='x',color='#dce5ed',zorder=0)
for h,mag,c,name in [(1,LAMBDA_S*V**2,ink,'Tree term   37.4'),(0,abs(a+b),amber,'Heavy scalar corrections   507 million')]:
    ax2.hlines(h,1,mag,lw=11,color=c,zorder=3)
    ax2.text(mag*(1.45 if h else .75),h+(.0 if h else .25),name,va='center' if h else 'bottom',ha='left' if h else 'right',color=c,weight='bold',fontsize=10.5)
fig.text(.066,.074,'Illustrative model at 200 TeV with fitted y = 0.3731. The upper curve follows a path between',fontsize=9.5,color=muted)
fig.text(.066,.047,'the two vacua at fixed field magnitudes. Mixing is a leading-log estimate.',fontsize=9.5,color=muted)
fig.savefig('symmetry-breaking.png')
