"""Plot the matched schedule tests and analytic reversal point."""
from onset import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
navy='#09182a'
muted='#bed0e8'
white='#f7fbff'
mint='#52e4c9'
gold='#ffca70'
pink='#f29ac1'
line='#30465f'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':white,'axes.facecolor':navy,
  'axes.labelcolor':muted,'axes.edgecolor':line,'xtick.color':muted,'ytick.color':muted,'font.size':11})
fig=plt.figure(figsize=(11,9.1),dpi=170,facecolor=navy)
def label(x,y,s,size,c=white,bold=False,align='left'):
    fig.text(x,y,s,fontsize=size,color=c,va='center',weight='bold' if bold else 'normal',ha=align)
label(.06,.946,'COSMIC ORIGINS    /    47                        INFLATION AND SYMMETRY BREAKING',11,mint,True)
label(.058,.877,'The field keeps an early preference',25,white,True)
label(.06,.823,'The same 4,096 starting regions were tested with four different histories of the force.',13,muted)
label(.06,.756,'Before',12,muted,True)
label(.225,.756,'After',12,muted,True)
label(.393,.756,'Regions favoring matter at every sampled point',12,muted,True)
def get(name):
    d=np.genfromtxt(out/(name+'.csv'),delimiter=',',names=True)
    return d[d['L']==.5][0]
g=get('grids')
p0=get('pulse')
for i,(s1,s2,n) in enumerate([('Off','Positive',g['late_pos']),('Positive','Off',p0['pulse_pos']),('Positive','Negative',p0['flip_pos']),('Positive','Positive',g['early_pos'])]):
    y=.698-i*.059
    for x,s in [(.06,s1),(.225,s2)]:
        label(x,y,s,13,{'Off':muted,'Positive':mint,'Negative':pink}[s],True)
    ax=fig.add_axes([.394,y-.014,.431,.028])
    ax.barh(0,1,height=1,color=line)
    ax.barh(0,n/4096,height=1,color=gold if i==1 else mint)
    ax.set(xlim=(0,1),ylim=(-.5,.5))
    ax.axis('off')
    label(.935,y,f'{n/4096:.2%}',13,gold if i==1 else white,True,'right')
label(.06,.455,'The switch happens when the field becomes unstable, after half an e-fold of expansion.',11,muted)
label(.06,.379,'What if the force reverses at the switch?',16,white,True)
a=fig.add_axes([.112,.145,.488,.185])
def ratio(t):
    x,v=mean(t)
    return (beta*x+v)*alpha*H**2/(F*force)-1
t=np.linspace(0,.5,400)
ys=np.array([ratio(h) for h in t])
cross=brentq(ratio,.01,.5)
a.plot(t,ys,c=white,lw=2.6)
a.axhline(0,color=muted,lw=1,ls='--')
a.axvline(cross,color=gold,lw=1,ls=':')
a.fill_between(t,ys,0,where=ys>=0,color=mint,alpha=.28)
a.fill_between(t,ys,0,where=ys<=0,color=pink,alpha=.28)
a.scatter([cross],[0],color=gold,zorder=4,s=48)
a.set(xlim=(0,.5),ylim=(-1.12,1.31))
a.set_xticks([0,.1,.2,.3,.4,.5])
a.set_yticks([-1,0,1],['−1','0','+1'])
a.tick_params(length=0,pad=7)
a.set_xlabel('Early force duration in e-folds',labelpad=7)
a.spines[['top','right']].set_visible(False)
label(.655,.31,'0.257 e-folds',18,gold,True)
label(.655,.257,'The two effects cancel here.',11,white)
label(.655,.21,'Shorter → later force wins',11,pink,True)
label(.655,.168,'Longer → early force wins',11,mint,True)
label(.06,.055,'The curve shows the mean shift relative to the size of the later push. Results depend on the chosen force and masses.',10,muted)
fig.savefig(out/'early-push.png')
