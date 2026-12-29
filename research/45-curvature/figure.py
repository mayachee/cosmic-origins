import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from pathlib import Path
root=Path(__file__).parent
def rows(name):
    d=np.loadtxt(root/(name+'-scan.csv'),delimiter=',',skiprows=1)
    return d[:,0]*1e17,d[:,2:5]/d[:,2:5].sum(axis=1,keepdims=True)
navy='#081527'
muted='#bed0e8'
white='#f7fbff'
mint='#52e4c9'
gold='#ffca70'
pink='#f29ac1'
line='#30465f'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':white,
    'axes.facecolor':navy,'axes.labelcolor':muted,'axes.edgecolor':line,
    'xtick.color':muted,'ytick.color':muted,'font.size':11})
fig=plt.figure(figsize=(11,8.8),dpi=170,facecolor=navy)
def label(x,y,s,size,c=white,bold=False,align='left'):
    fig.text(x,y,s,fontsize=size,color=c,va='center',weight='bold' if bold else 'normal',ha=align)
label(.056,.944,'COSMIC ORIGINS    /    45                          A TEST OF THE MATTER PREFERENCE',11,mint,True)
label(.054,.874,'The sign of the interaction decides',24,white,True)
label(.056,.818,'The universe expands in every trial. Only the added coupling changes across the three cases.',12,muted)
label(.056,.745,'All 2,109 points in each region were checked for agreement.',14,white,True)
label(.057,.688,'●  Matter throughout',12,mint,True)
label(.37,.688,'●  Mixed',12,gold,True)
label(.61,.688,'●  Antimatter throughout',12,pink,True)
x,d=rows('base')
ax=fig.add_axes([.243,.468,.697,.186])
for i,q in enumerate([1,0,-1]):
    off=0
    for c,v in zip([mint,gold,pink],d[np.argmin(abs(x-q)),[0,2,1]]):
        ax.barh(2-i,v,left=off,color=c,height=.65)
        if v>.1:ax.text(off+.5*v,2-i,f'{100*v:.1f}%',va='center',ha='center',color=navy,weight='bold',fontsize=13)
        off+=v
    ax.text(-.03,2-i,['Positive','Zero','Negative'][i],va='center',ha='right',fontsize=13)
ax.set_xlim(0,1)
ax.axis('off')
label(.056,.419,'Each row uses the same 8,192 random initial fields. The nonzero couplings are +10⁻¹⁷ and −10⁻¹⁷.',11,muted)
label(.056,.351,'A later transition reduces the fraction favoring matter everywhere',14,white,True)
a=fig.add_axes([.122,.123,.55,.176])
for j,(nm,c,ls) in enumerate([('base',mint,'-'),('delay1',gold,'--'),('delay2',pink,':')]):
    x,d=rows(nm)
    a.plot(x,d[:,0],color=c,lw=2.6,ls=ls)
    a.scatter([1],[d[np.argmin(abs(x-1)),0]],color=c,s=38,zorder=6)
    label(.707,.266-.055*j,['Early start','1 e-fold later','2 e-folds later'][j],11,c,True)
    label(.945,.266-.055*j,f'{100*d[np.argmin(abs(x-1)),0]:.1f}%',11,c,True,'right')
a.axvline(1,ls='--',lw=1,color=muted)
a.set(ylim=(0,1.03),xlim=(-1.5,1.5))
a.set_yticks([0,.5,1],['0%','50%','100%'])
a.spines[['top','right']].set_visible(False)
a.tick_params(length=0,pad=6)
a.set_xlabel('Signed coupling in units of 10⁻¹⁷',labelpad=6)
label(.707,.316,'At +10⁻¹⁷',11,muted)
label(.056,.02,'Conditional simulation of the initial field. These percentages are not observations of the universe.',10,muted)
fig.savefig(root/'sign-test.png')
