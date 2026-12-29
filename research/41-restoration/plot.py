"""Draw the decay clock and the constant-temperature-ratio test."""
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
from heat import *
navy='#081527'
muted='#b4c9df'
white='#f5f9ff'
mint='#53e3c0'
gold='#ffcb74'
pink='#ff9aa6'
line='#2f4962'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':white,
    'axes.facecolor':navy,'axes.labelcolor':muted,'axes.edgecolor':line,
    'xtick.color':muted,'ytick.color':muted,'font.size':12})
fig=plt.figure(figsize=(12,8),dpi=180,facecolor=navy)
def label(x,y,s,size,c=white,bold=False):
    fig.text(x,y,s,fontsize=size,color=c,va='center',weight='bold' if bold else 'normal')
label(.058,.945,'COSMIC ORIGINS    /    41                                     REHEATING TEST',11,mint,True)
label(.056,.877,'Can a matter preference survive the heat?',24,white,True)
label(.058,.821,'The field must favor matter while enough parent particles are still decaying.',14,muted)
for x,s,c in [(.058,'1    When does the bias vanish?',gold),(.54,'2    What if the field stays cooler?',mint)]:
    label(x,.723,s,14,c,True)
def panel(x):
    ax=fig.add_axes([x,.337,.369,.328])
    ax.set_xscale('log')
    ax.set_ylim(0,151)
    ax.set_yticks([0,50,100,150],['0%','50%','100%','150%'])
    ax.set_axisbelow(True)
    ax.grid(axis='y',color=line,lw=.8)
    ax.axhline(100,color=white,ls=(0,(4,4)),lw=1.3)
    ax.tick_params(length=0,pad=8,labelsize=11)
    ax.xaxis.set_minor_locator(NullLocator())
    ax.spines[['top','right']].set_visible(False)
    return ax
a=panel(.092)
b=panel(.575)
v=np.geomspace(.002,10,800)
a.set_xlim(v[0],v[-1])
a.plot(v,-100*rel*np.expm1(-v),color=gold,lw=3)
a.set_xticks([.01,.1,1,10],['0.01','0.1','1','10'])
a.set_xlabel('Time before loss, in parent lifetimes',labelpad=13)
a.scatter([.01,-log1p(-1/rel)],[100*rel*(-expm1(-.01)),100],color=gold,s=55,zorder=4)
a.text(.003,107,'Required excess',fontsize=11)
a.annotate('1.36% at 0.01',(.01,1.36),(.005,37),color=gold,weight='bold',fontsize=11,arrowprops=dict(arrowstyle='-',color=gold,lw=1.3))
a.text(2.3,76,'1.31',color=gold,weight='bold',ha='center')
v=np.geomspace(1.e-6,1.e-3,420)
b.set_xlim(v[0],v[-1])
b.plot(v,[100*rel*keep(t) for t in v],lw=3,color=mint)
b.set_xticks([1e-6,1e-5,1e-4,1e-3],['0.000001','0.00001','0.0001','0.001'])
b.set_xlabel('Field temperature / plasma temperature',labelpad=13)
b.scatter([threshold,1e-4],[100,100*rel*keep(1e-4)],color=mint,s=55,zorder=4)
b.text(1.25e-6,75,'1 / 16,600',weight='bold',color=mint)
b.annotate('',(threshold,100),(7.e-6,78),arrowprops=dict(arrowstyle='-',color=mint,lw=1.3))
b.text(1.3e-4,48,'48.5%',weight='bold',color=mint)
label(.058,.189,'Full bias until sudden loss',13,gold,True)
label(.058,.14,'At least 1.31 lifetimes are needed to reach',12,muted)
label(.058,.103,'the target if all regions favor matter.',12,muted)
label(.54,.189,'Instant tracking of the thermal minimum',13,mint,True)
label(.54,.14,'Even with perfect recovery of the sign,',12,muted)
label(.54,.103,'the field must stay far cooler than the plasma.',12,muted)
label(.058,.037,'Both curves show the maximum fraction of the baryon target in separate models. Values above 100% overshoot it.',10,white)
fig.savefig(base/'thermal-test.png')
