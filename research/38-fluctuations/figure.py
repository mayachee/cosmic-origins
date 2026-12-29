from choice import *
import matplotlib.pyplot as plt
from matplotlib.patches import Circle,Rectangle
bg,fg,muted,blue,amber,pink,slate='#081728','#F5FAFE','#C2D4E5','#4AE0DA','#FFC36E','#FD95B8','#38536C'
fig=plt.figure(figsize=(10,9.2),facecolor=bg)
ax=fig.add_axes([0,0,1,1],facecolor=bg,xlim=(0,1000),ylim=(920,0))
ax.axis('off')
def text(x,y,s,sz=14,c=fg,heavy=False,align='left'):
    ax.text(x,y,s,ha=align,va='center',fontsize=sz,fontweight='bold' if heavy else 'normal',color=c)
def line(x,y,u,v,c=slate):
    ax.plot([x,u],[y,v],color=c,lw=1.9,zorder=0)
def bead(x,y,c):
    ax.add_patch(Circle((x,y),14,fc=c))
text(56,52,'COSMIC ORIGINS    /    38       •       STOCHASTIC MODEL',12,blue,True)
text(54,119,'Will every region pick the same side?',27,fg,True)
text(55,176,'Eight regions share a starting field. Each then gets a random change.',16,muted)
for i,(label,color,pts) in enumerate([('All matter',amber,[amber]*8),('All antimatter',pink,[pink]*8),('Mixed',fg,[amber,pink,pink,amber,pink,pink,amber,amber])]):
    x=195+i*305
    for j,c in enumerate(pts):
        x1=x+34*(j-3.5)
        line(x,242,x1,325)
        bead(x1,325,c)
    bead(x,242,blue)
    text(x,375,label,15,color,True,'center')
    p=tree()[1]
    text(x,427,f'{100*(p if i<2 else 1-2*p):.2f}%',23,fg,True,'center')
line(55,477,945,477)
text(55,530,'Chance that all regions agree, either way',19,fg,True)
text(55,573,'Each doubling of the radius multiplies the region count by eight.',14,muted)
for i,p in enumerate(2*tree()[:4]):
    y=632+i*56
    text(55,y,f'{8**i} region'+('s' if i else ''),14,fg,True)
    ax.add_patch(Rectangle((246,y-11),546,22,fc=slate))
    ax.add_patch(Rectangle((246,y-11),546*p,22,fc=blue))
    text(940,y,f'{100*p:.2f}%',15,blue,True,'right')
text(55,871,'Calculated before reheating. The model gives neither sign a built-in advantage.',13,muted)
fig.savefig(base/'one-choice.png',dpi=160)
