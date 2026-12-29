from theory import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
navy='#122d45';teal='#00695f';rust='#ac4618';gray='#496477';bg='#f8fbfc'
fig=plt.figure(figsize=(11.6,7.25),facecolor=bg)
def lab(x,y,s,z=12,c=navy,b=False,ha='left'):
    fig.text(x,y,s,fontsize=z,color=c,weight='bold' if b else 'normal',ha=ha,va='center')
lab(.055,.932,'COSMIC ORIGINS   /   25                               THREE QUANTUM MODES',11,teal,True)
lab(.055,.842,'Which detector can see the correlation?',23,navy,True)
lab(.055,.765,'Reverse the relative sign of two quantum amplitudes. The excitation counts stay the same.',12.8,gray)
ax=fig.add_axes([.13,.296,.514,.355],facecolor=bg)
ax.set_ylim(.33,1.03);ax.set_xlim(-.6,.6)
ax.set_yticks([.4,.5,.6,.7,.8,.9,1]);ax.yaxis.set_major_formatter(PercentFormatter(1,0))
ax.grid(axis='y',color='#dce6ee',zorder=0);ax.set_xticks([-.6,-.3,0,.3,.6])
ax.tick_params(length=0,pad=7,labelsize=11,colors=gray);ax.spines[:].set_visible(False)
ax.axvline(0,color=gray,ls=':',lw=1.2)
x=np.linspace(-.6,.6,501)
ax.plot(x,1/(1+x*x),color=rust,lw=3)
ax.plot(x,.5+(2/pi)**1.5*x/(4*(1+x*x)),color=teal,lw=3)
ax.axhline(.5,color=gray,ls='--',lw=1.3)
for t in [-.3,.3]:
    for v,c in [(1/(1+t*t),rust),(.5+(2/pi)**1.5*t/(4*(1+t*t)),teal)]:
        ax.scatter(t,v,color=c,s=58,zorder=6)
ax.set_xlabel('Relative amplitude x',color=gray,labelpad=10,fontsize=12)
ax.set_ylabel('Chance the memory reads 0',color=gray,labelpad=9,fontsize=12)
lab(.685,.638,'At x = −0.3 and +0.3',12,navy,True)
lab(.685,.547,'Excitation counts',12,rust,True)
lab(.685,.483,'91.74%   /   91.74%',15,rust,True)
lab(.685,.407,'Field signs',12,teal,True)
lab(.685,.344,'46.50%   /   53.50%',15,teal,True)
lab(.055,.164,'The high orange baseline comes from starting near the vacuum. It cannot tell the two signs apart.',11.5,navy,True)
lab(.055,.096,'Illustration using a deliberately enlarged signal in the state proportional to |000⟩ + x |111⟩.',11,gray)
lab(.055,.046,'The inflation example gives x ≈ 9 × 10⁻⁹ in the isolated three-mode approximation.',10.4,gray)
fig.savefig(root/'field-readout.png',dpi=180)
