import memory as m
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Circle
bg,fg,soft,teal,amber='#081728','#F5FAFE','#BCD0E0','#4AE0DA','#FFBE78'
plt.rcParams.update({'font.size':12,'text.color':fg,'axes.labelcolor':soft,'xtick.color':soft,'ytick.color':soft,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':'#506780'})
fig=plt.figure(figsize=(10,8.45),facecolor=bg)
def title(x,y,s,size,col=fg,b=True):
    fig.text(x,y,s,fontsize=size,color=col,weight='bold' if b else 'normal')
title(.055,.936,'COSMIC ORIGINS    /    37      •      HYPOTHETICAL MODEL',12,teal)
title(.055,.866,'Could one region explain our sky?',27)
title(.055,.81,'Inflation can stretch a shared choice. Reheating can weaken it.',16,soft,False)
ax=fig.add_axes([.045,.459,.30,.316],facecolor=bg)
ax.set(xlim=(-1.08,1.08),ylim=(-1.08,1.08),aspect='equal')
ax.set_axis_off()
ax.add_patch(Circle((0,0),1,ec=teal,fc='#133A46',lw=2))
ax.add_patch(Circle((0,0),1/m.cover,ec=amber,fc=amber))
ax.text(0,.35,'Expanded region',color=teal,ha='center',weight='bold')
ax.text(0,-.32,'Observable sky',color=amber,ha='center',weight='bold')
title(.388,.693,'1    Enough room',18)
title(.388,.637,'The outer radius is 9.9 times the inner radius.',15,teal)
title(.388,.583,'This assumes one uniform patch at the start',14,soft,False)
title(.388,.54,'of expansion, with our view centered inside it.',14,soft,False)
title(.055,.422,'2    How much of the original field remains?',18)
bx=fig.add_axes([.12,.16,.807,.205],facecolor=bg)
x,y,_=np.loadtxt(m.base/'memory.csv',delimiter=',',skiprows=1).T
bx.semilogx(x,100*y,color=teal,lw=3)
bx.set(xlim=(.1,135),ylim=(-4,112),yticks=[0,50,100],yticklabels=['0%','50%','100%'],xticks=[.1,1,10,100],xticklabels=['0.1','1','10','100'],xlabel='Field relaxation rate relative to the parent decay rate')
bx.minorticks_off()
bx.grid(axis='y',color='#294151')
for rate,off in [(1,(8,2)),(10,(8,5)),(100,(-58,13))]:
    val=100*m.hot(rate)
    bx.scatter(rate,val,s=54,color=amber,zorder=3)
    bx.annotate(f'{val:.3g}%',(rate,val),xytext=off,textcoords='offset points',color=amber,weight='bold')
title(.055,.034,'The curve shows field strength after heating. It gives no probability for which sign wins.',12,soft,False)
fig.savefig(m.base/'inflation-memory.png',dpi=160)
