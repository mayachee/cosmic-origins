from collisions import OUT,stopping
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
navy='#172e47';gray='#476077';teal='#007369';gold='#b3451a'
fig=plt.figure(figsize=(9,6),dpi=180)
def label(x,y,s,size,c=navy,bold=False):
    fig.text(x,y,s,fontsize=size,color=c,weight='bold' if bold else 'normal')
label(.055,.934,'COSMIC ORIGINS     /     MOVING STRING SEGMENTS',10,teal,True)
label(.055,.849,'Why three dimensions can win, then lose',21,navy,True)
label(.055,.787,'Each stage needs a contact to advance. More attempts can also allow a fourth stage.',11,gray)
ax=fig.add_axes([.113,.259,.825,.435])
x=np.geomspace(1,100000,601)
for par,c,style in [(False,teal,'-'),(True,gold,'--')]:
    ax.semilogx(x,[100*stopping(.01,r,par)[3] for r in x],color=c,lw=2.6,ls=style)
for i,offset in [(10,(0,13)),(300,(-10,-25)),(30000,(0,13))]:
    y=100*stopping(.01,i)[3]
    ax.scatter(i,y,s=48,c=teal,zorder=5)
    ax.annotate(f'{y:.1f}%',(i,y),xytext=offset,textcoords='offset points',ha='center',color=teal,fontsize=10.5,weight='bold')
ax.set(xlim=(1,100000),ylim=(0,103),yticks=range(0,101,25),xticks=[1,10,100,1000,10000,100000])
ax.set_xticklabels(['1','10','100','1,000','10,000','100,000'])
ax.set_yticklabels(['0%','25%','50%','75%','100%'])
ax.set_xlabel("Independent attempts per stage  ·  logarithmic scale",labelpad=7,color=navy)
ax.tick_params(axis='both',which='both',length=0,pad=7,colors=gray)
ax.grid(axis='y',color='#dbe5eb')
ax.spines[:].set_visible(False)
label(.056,.719,'Chance of stopping at 3',10,navy,True)
label(.454,.719,'━━  Random orientations',10,teal,True)
label(.748,.719,'- - -  Parallel',10,gold,True)
label(.055,.090,'Illustrative rule with a contact range of 1% of segment length. Initial offsets span a ball of radius 2 lengths.',9,gray)
label(.055,.043,'The curves describe the model. They give no probability for the number of dimensions in our universe.',9,gray)
fig.savefig(OUT/'winding-test.png')
