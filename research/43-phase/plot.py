"""Potential shapes from the finite one-loop determinant."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from symmetry import *
navy='#081527'
muted='#bed0e8'
white='#f7fbff'
mint='#52e4c9'
gold='#ffca70'
pink='#f29ac1'
line='#2e465f'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':white,
    'axes.facecolor':navy,'axes.labelcolor':muted,'axes.edgecolor':line,
    'xtick.color':muted,'ytick.color':muted,'font.size':12})
fig=plt.figure(figsize=(12,7.9),dpi=170,facecolor=navy)
def label(x,y,s,size,c=white,bold=False,align='left'):
    fig.text(x,y,s,fontsize=size,color=c,va='center',weight='bold' if bold else 'normal',ha=align)
label(.056,.942,'COSMIC ORIGINS    /    43                          QUANTUM CORRECTIONS',11,mint,True)
label(.054,.868,'Which direction does the field prefer?',25,white,True)
label(.056,.797,'A valley is a stable angle. Opposite angles give opposite preferences in particle decays.',14,muted)
xx=np.linspace(-65,65,601)
z=np.cos(np.radians(xx))
for i,(name,angle,coeff,color,top,low) in enumerate([
        ('Before corrections',45,0,gold,'Two equal valleys','Assumed starting potential'),
        ('Original scale',0,A/(m*F0)**2,white,'One valley at 0°','The decay bias vanishes'),
        ('Larger scale',24.63810785507,.5*(1-z0/cos(np.deg2rad(24.63810785507))),mint,'Two valleys at ±24.6°','Both signs remain possible')]):
    x=.061+.315*i
    label(x+.13,.684,name,15,color,True,'center')
    a=fig.add_axes([x,.345,.26,.275])
    def fun(q):return (q-z0)**2+2*coeff*(1-q**2)
    E=fun(z)
    bot=fun(cos(np.deg2rad(angle)))
    E=(E-bot)/(max(E)-bot)
    a.set_xlim(-68,68)
    a.set_ylim(-.08,1.08)
    a.set_xticks([-60,-30,0,30,60],['−60°','−30°','0°','30°','60°'])
    a.set_yticks([])
    a.axvline(0,color=line,lw=1.3,ls='--')
    a.tick_params(length=0,pad=7,labelsize=10)
    a.spines[['left','top','right']].set_visible(False)
    a.fill_between(xx,E,-.08,color=color,alpha=.055)
    a.plot(xx,E,lw=2.9,color=color)
    if angle==0:a.scatter([0],[0],s=70,color=white,zorder=5)
    else:
        a.scatter([-angle,angle],[0,0],s=70,color=[pink,mint],edgecolor=navy,zorder=5)
    label(x+.13,.247,top,13,white,True,'center')
    label(x+.13,.196,low,11.5,muted,False,'center')
label(.06,.113,'●   Antimatter excess',12,pink,True)
label(.359,.113,'●   No excess',12,white,True)
label(.61,.113,'●   Matter excess',12,mint,True)
label(.06,.047,'Each plot has its own energy scale. The larger-scale example fits the observed amount on the positive branch.',11,muted)
fig.savefig(out/'vacuum-angle.png')
