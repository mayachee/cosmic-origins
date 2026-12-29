from grid import *
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.patches import Circle
bg,fg,sub,teal,gold,magenta='#081526','#F8FCFF','#C3D3E5','#58E4D5','#FFBE62','#EE8CBE'
fig=plt.figure(figsize=(10,9),facecolor=bg)
def label(x,y,s,size,c=fg,bold=False,align='left'):
    fig.text(x,y,s,color=c,fontsize=size,fontweight='bold' if bold else 'normal',ha=align,va='center')
label(.055,.944,'COSMIC ORIGINS    /    40        •        3D FIELD SIMULATION',12,teal,True)
label(.053,.864,'A deeper valley can preserve either sign',24,fg,True)
label(.055,.795,'Each row follows the same slice of a simulated region as space expands.',15,sub)
for i,(desc,color,seed) in enumerate([('Matter',gold,40002),('Antimatter',magenta,40001),('Mixed',fg,40004)]):
    x,frames=trial(seed,images=True)
    label(.057,.625-.18*i,desc,13,color,True)
    for j,img in enumerate(frames):
        cx=.337+.247*j;cy=.625-.18*i
        if not i:label(cx,.737,['Early growth','Horizon exit','Later'][j],13,fg,True,'center')
        ax=fig.add_axes([cx-.087,cy-.085,.174,.17],facecolor=bg)
        ext=x[-1]+.5*(x[1]-x[0])
        im=ax.imshow(img,extent=(-ext,ext,-ext,ext),cmap=LinearSegmentedColormap.from_list('sign',[gold,'#233249',magenta]),vmin=-1,vmax=1,interpolation='nearest')
        circle=Circle((0,0),exp(-sep),edgecolor='#496077',lw=1.2,fc='none')
        ax.add_patch(circle)
        im.set_clip_path(circle)
        ax.set(xlim=(-.105,.105),ylim=(-.105,.105))
        ax.set_axis_off()
        if i==2:label(cx,.149,['1.78 e-folds','2.29 e-folds','6.00 e-folds'][j],12,sub,False,'center')
label(.055,.085,'47 matter-favoring     •     44 antimatter-favoring     •     69 mixed',16,teal,True)
label(.055,.036,'Counts use all 257 sampled sites in each sphere. Colors show field values.',12,sub)
fig.savefig(root/'vacuum-regions.png',dpi=170)
