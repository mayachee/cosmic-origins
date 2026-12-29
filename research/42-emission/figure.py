import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from test_source import *
from inflation import sep
navy='#081527'
muted='#bbcfe6'
white='#f5f9ff'
mint='#53e3c0'
gold='#ffcb74'
pink='#ff9aa6'
line='#2f4962'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':white,
    'axes.facecolor':navy,'axes.labelcolor':muted,'axes.edgecolor':line,
    'xtick.color':muted,'ytick.color':muted,'font.size':12})
fig=plt.figure(figsize=(11,8.2),dpi=175,facecolor=navy)
def label(x,y,s,size,c=white,bold=False):
    fig.text(x,y,s,fontsize=size,color=c,va='center',weight='bold' if bold else 'normal')
label(.064,.944,'COSMIC ORIGINS    /    42                         TWO DECAY CHANNELS AND A RADIATED SCALAR',11,mint,True)
label(.062,.875,'A stronger matter bias comes at a cost',24,white,True)
label(.064,.817,'The same interaction can emit an extra particle, leaving fewer decays to generate the bias.',13,muted)
label(.064,.742,'01    How much of the required matter excess can this source produce?',15,white,True)
a=fig.add_axes([.162,.426,.757,.254])
f,F,_=np.loadtxt(out/'ceiling.csv',delimiter=',',skiprows=1).T
a.loglog(f,F,color=mint,lw=3)
a.set(xlim=(10,1e14),ylim=(1e-10,20))
a.set_yticks([1e-9,1e-6,1e-3,1],['1 billionth','1 millionth','1 thousandth','Full target'])
a.set_xticks([1e2,1e5,1e8,1e11,1e14])
a.set_xlabel('Cold field value f  (GeV)    •    logarithmic scales',labelpad=6)
a.axhline(1,ls=(0,(3,3)),lw=1.1,color=white)
a.grid(axis='y',color=line,lw=.7)
a.set_axisbelow(True)
a.spines[['top','right']].set_visible(False)
a.scatter([f0,fcrit],[cap(f0),1],s=65,c=[gold,mint],zorder=4)
a.annotate('Original field\n39.6 GeV',(f0,cap(f0)),(32,2e-6),color=gold,weight='bold',fontsize=12,
           arrowprops={'arrowstyle':'-','color':gold})
a.annotate('First reaches target\n49 billion GeV',(fcrit,1),(1.2e13,1.3e-5),ha='right',color=mint,weight='bold',fontsize=12,
           arrowprops={'arrowstyle':'-','color':mint})
label(.064,.275,'02    Increasing the field value also changes inflationary timing',15,white,True)
b=fig.add_axes([.211,.109,.708,.104])
times=[float(t.split()[-3]) for t in (out/'timing.txt').read_text().splitlines() if '601 ' in t and t.startswith('nodes')]
assert len(times)==3
b.set(xlim=(0,7),ylim=(-.5,2.5))
b.set_yticks([2,1,0],['39.6 GeV','49 billion GeV','1 trillion GeV'])
b.spines[:].set_visible(False)
b.tick_params(length=0,pad=6,labelsize=11)
b.axvline(sep,color=white,ls='--',lw=1.2)
b.text(sep,2.65,'Horizon exit',ha='center',fontsize=11)
for y,t,c in zip([2,1,0],times,[gold,mint,mint]):
    b.plot([0,t],[y,y],color=c,lw=3)
    b.scatter([t],[y],s=40,color=c)
    b.text(t+.14 if y!=2 else t-.17,y,f'{t:.2f}',ha='right' if y==2 else 'left',color=c,va='center',fontsize=11,weight='bold',bbox=dict(facecolor=navy,edgecolor='none',pad=0.4))
label(.064,.031,'Top shows the fixed-yield ceiling. Bottom shows when linear growth breaks down, in e-folds since the model began.',10,muted)
fig.savefig(out/'decay-test.png')
