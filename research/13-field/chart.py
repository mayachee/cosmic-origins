from field import *
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
navy='#132d45';muted='#465e73';back='#f7fafb'
mpl.rcParams.update({'font.family':'DejaVu Sans','text.color':navy,'axes.labelcolor':muted,'xtick.color':muted,'ytick.color':muted,'font.size':12,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.spines.bottom':False})
fig=plt.figure(figsize=(10.8,7.05),facecolor=back)
def label(x,y,s,size=12,c=navy,weight='normal'):
    fig.text(x,y,s,fontsize=size,color=c,weight=weight)
label(.06,.935,'COSMIC ORIGINS     /     13                                      QUANTUM FIELD TEST',11,'#006f69','bold')
label(.06,.854,'Can a quantum field start expansion?',25,navy,'bold')
label(.06,.795,'The phase controls how the field and its rate of change fluctuate together.',13,muted)
ax=fig.add_axes([.115,.239,.585,.446],facecolor=back)
ax.set_ylim(-.08,.14);ax.set_xlim(0,5)
ax.set_yticks([-.05,0,.05,.1]);ax.set_yticklabels(['−0.05','0','+0.05','+0.10'])
ax.set_xlabel('Time in curvature units  (κt)',labelpad=9)
ax.tick_params(length=0,pad=7)
ax.grid(axis='y',color='#dce6ea')
ax.axhline(0,color=navy,lw=1.1)
label(.063,.715,'Accumulated energy + pressure',12,navy,'bold')
label(.729,.715,'Geometry in simulation',12,navy,'bold')
sol=mode(1,0);t=np.linspace(0,5,401)
for phase,name,color,style,out in [(-.5,'−90°','#9c4d14','--','Contraction'),(0,'0°','#5057a4',':','Contraction'),(.5,'+90°','#00736b','-','3 dimensions grow')]:
    y=signal(sol,0,.2,phase*np.pi,t)[1];last=signal(sol,0,.2,phase*np.pi,36)[1]
    ax.plot(t,y,c=color,ls=style,lw=3)
    ax.scatter([5],[y[-1]],s=48,c=color,clip_on=False,zorder=9)
    yp=.239+.446*(y[-1]+.08)/.22
    label(.728,yp+.009,f'{name}    {last:+.4f}'.replace('-','−'),13,color,'bold')
    label(.728,yp-.032,out,12,navy)
fig.add_artist(plt.Line2D([.06,.945],[.125,.125],transform=fig.transFigure,color='#ccdadf'))
label(.06,.078,'Curves show a weighted sum on a fixed geometry. Outcomes come from separate simulations.',11,muted)
label(.06,.037,'Model units   •   One scalar mode   •   m/κ = 1   •   r = 0.20   •   Fluxes (2, 4, 6, 8)   •   No observational data',10,muted)
fig.savefig(root/'quantum-pulse.png',dpi=180)
