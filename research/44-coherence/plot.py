import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle
from domains import *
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
fig=plt.figure(figsize=(11,9),dpi=170,facecolor=navy)
def label(x,y,s,size,c=white,bold=False,align='left'):
    fig.text(x,y,s,fontsize=size,color=c,va='center',weight='bold' if bold else 'normal',ha=align)
label(.056,.955,'COSMIC ORIGINS    /    44                           INFLATION AND THE MATTER EXCESS',11,mint,True)
label(.054,.891,'One region can agree on a sign',25,white,True)
label(.056,.831,'Across 8,192 simulated regions, matter and antimatter were almost equally common.',13,muted)
data=np.load(out/'examples.npz')
x,y,w=data['xyz'].T
mask=w==0
for i,(name,color,text) in enumerate([('Matter throughout',mint,'3,083 regions'),('Both signs',gold,'2,037 regions'),('Antimatter throughout',pink,'3,072 regions')]):
    xc=.19+i*.31
    ax=fig.add_axes([xc-.105,.551,.21,.24])
    val=data['field'][i,mask]
    colors=np.where(val>0,mint,pink)
    ax.scatter(x[mask],y[mask],s=31,c=colors,lw=0)
    ax.add_patch(Circle((0,0),8.6,edgecolor=line,facecolor='none',lw=1.3))
    ax.set(xlim=(-9,9),ylim=(-9,9),aspect='equal')
    ax.axis('off')
    label(xc,.524,name,13,color,True,'center')
    label(xc,.49,text,12,white,False,'center')
label(.5,.439,'Each disk shows a central slice. Counts use all 2,109 sampled locations in each sphere.',11,muted,False,'center')
label(.055,.36,'Starting later makes agreement less likely',18,white,True)
a=fig.add_axes([.277,.135,.60,.179])
results=np.genfromtxt(out/'survey.csv',delimiter=',',names=True,dtype=None,encoding='utf8')
for i,row in enumerate(results[[0,4,5]]):
    a.barh(2-i,1,height=.51,color=line)
    a.barh(2-i,row['uniform'],height=.51,color=mint)
    a.text(1.035,2-i,format(row['uniform'],'.2%'),va='center',weight='bold',color=mint)
a.set(xlim=(0,1),ylim=(-.5,2.5))
a.set_yticks([2,1,0],['Early start','1 e-fold later','2 e-folds later'])
a.tick_params(length=0,pad=12)
a.spines[:].set_visible(False)
a.set_xticks([])
label(.056,.088,'Teal bars show the fraction with a single sign of either kind. Each later start uses 4,096 trials.',11,muted)
label(.056,.047,'An e-fold means distances grow by a factor of 2.72. The results depend on the assumed starting fluctuations.',10.5,muted)
fig.savefig(out/'one-sign.png')
