"""Illustrate two different bounce examples. Energy units in GeV."""
from bounce import *
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
navy='#08172a'
muted='#bdd0e6'
white='#f7fbff'
mint='#54e6c6'
gold='#ffca70'
pink='#fb99bd'
line='#32475e'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':white,'axes.facecolor':navy,
  'axes.labelcolor':muted,'axes.edgecolor':line,'xtick.color':muted,'ytick.color':muted,'font.size':11})
fig=plt.figure(figsize=(11,9.6),dpi=170,facecolor=navy)
def label(x,y,s,size,c=white,bold=False,align='left'):
    fig.text(x,y,s,fontsize=size,color=c,va='center',weight='bold' if bold else 'normal',ha=align)
label(.062,.949,'COSMIC ORIGINS    /    48                         TWO BOUNCE MODELS',11,mint,True)
label(.059,.887,'What can a field carry through a bounce?',23,white,True)
label(.062,.807,'1    Opposite pushes can leave a lasting displacement',16,white,True)
label(.062,.767,'Free test field in the effective quantum bounce. The force reverses at time zero.',12,muted)
def chart(x,y,w,h):
    a=fig.add_axes([x,y,w,h])
    a.spines[['top','right']].set_visible(False)
    a.tick_params(length=0,pad=7)
    a.grid(color=line,axis='y',alpha=.65)
    a.set_axisbelow(True)
    return a
T=10.
u=np.linspace(-T,T,1201)
def j(x):return .5*(x*np.hypot(1,x)+np.arcsinh(x))
v=(j(T)-j(abs(u)))/np.hypot(1,u)
from scipy.integrate import cumulative_trapezoid
x=cumulative_trapezoid(v,u,initial=0)
assert abs(x[-1]-255.8123477787)<.001
a=chart(.111,.526,.565,.190)
a.plot(u,x/x[-1],color=mint,lw=3)
a.plot(u,v/max(v),color=gold,lw=2.3)
a.axvline(0,color=white,lw=1,ls=':')
a.set_xlim(-10,10)
a.set_ylim(-.06,1.15)
a.set_xticks([-10,-5,0,5,10])
a.set_yticks([0,.5,1],['0','½','1'])
a.set_xlabel('Time in bounce units',labelpad=6)
a.text(-5.7,1.027,'Contraction',ha='center',fontsize=11)
a.text(5.3,.61,'Expansion',ha='center',fontsize=11)
for l,y,c in [('Position',.68,mint),('Speed',.603,gold)]:
    label(.728,y,l,13,c,True)
label(.728,.65,'Ends away from zero',11,muted)
label(.728,.573,'Returns to zero',11,muted)
label(.728,.526,'Each curve uses its own peak.',10,muted)
label(.062,.395,'2    The same early push can favor opposite outcomes',16,white,True)
label(.062,.355,'Closed universe with the Step 47 field. Only its mass before the instability changes.',12,muted)
a=chart(.111,.132,.565,.18)
x,y=np.loadtxt(out/'mass-scan.csv',delimiter=',',skiprows=1).T
a.set_xlim(.7,4)
a.set_ylim(-1.3,6.7)
a.axhline(0,color=white,ls='--',lw=1)
a.plot(x,y,color=white,lw=2)
a.fill_between(x,0,y,where=y>=0,color=mint,alpha=.27,interpolate=True)
a.fill_between(x,0,y,where=y<0,color=pink,alpha=.6,interpolate=True)
a.set_xticks([1,2,3,4])
a.set_yticks([0,2,4,6])
a.set_xlabel('Field mass / inflationary scale',labelpad=6)
for k,c in [(1,mint),(3,pink)]:
    a.scatter(k,np.interp(k,x,y),s=65,c=c,zorder=4,edgecolors=navy)
label(.728,.281,'Above zero',12,mint,True)
label(.728,.249,'Favors matter',12,muted)
label(.728,.205,'Below zero',12,pink,True)
label(.728,.174,'Favors antimatter',12,muted)
label(.062,.035,'Lower curve shows the signed growing field amplitude in GeV. Each test assumes a force with a chosen initial sign.',10,muted)
fig.savefig(out/'bounce-memory.png')
