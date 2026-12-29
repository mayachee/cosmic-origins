from bound import OUT,interval
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
import csv
rows=list(csv.DictReader((OUT/'runs.csv').open()))[:10]
ink='#142e48'; teal='#007269'; gray='#425e75'; orange='#b54b16'
fig=plt.figure(figsize=(9.6,7.3),dpi=170)
def label(x,y,msg,size=11,c=ink,b=False):
    fig.text(x,y,msg,fontsize=size,color=c,weight='bold' if b else 'normal')
label(.055,.947,'COSMIC ORIGINS     /     NINE COMPACT DIRECTIONS',10,teal,True)
label(.055,.875,'Three directions can grow, but why only three?',20,ink,True)
label(.055,.824,'Three was the most common outcome at one setting. Other settings favored fewer or more.',11,gray)
label(.055,.756,'Number of directions that lost their winding',13,ink,True)
for j,i in enumerate([2,5,8]):
    row=rows[i]
    ax=fig.add_axes([.075+.311*j,.485,.26,.193])
    probs=np.array([float(row['P'+str(m)]) for m in range(10)])
    ax.bar(range(10),100*probs,color=[orange if m==3 else '#557795' for m in range(10)],width=.76,zorder=3)
    ax.set(xlim=(-.65,9.65),ylim=(0,42),xticks=range(10),yticks=[0,20,40],yticklabels=['0%','20%','40%'] if j==0 else ['','',''])
    ax.tick_params(length=0,labelsize=9,colors=gray)
    ax.spines[:].set_visible(False);ax.grid(axis='y',color='#dce4ea')
    ax.set_title('Strength '+row['a']+'   ·   mode '+row['mode'],fontsize=11,color=ink,pad=9)
    ax.set_xlabel(f'Exactly three    {probs[3]*100:.1f}%',color=orange,fontsize=10.5,weight='bold',labelpad=6)
fig.add_artist(plt.Line2D([.055,.95],[.387,.387],color='#d5e1e8'))
label(.055,.333,'Probability of exactly three',13,ink,True)
ax=fig.add_axes([.106,.131,.527,.165])
xs=np.linspace(0,2.05,250)
ax.plot(xs,[interval(x)[1]*100 for x in xs],color=teal,lw=2.5)
ax.scatter([float(r['a']) for r in rows],[100*float(r['P3']) for r in rows],s=30,color=orange,zorder=3)
ax.set(ylim=(0,35),xlim=(0,2.05),yticks=[0,10,20,30],yticklabels=['0%','10%','20%','30%'],xticks=[0,.5,1,1.5,2])
ax.grid(axis='y',color='#dce4ea');ax.spines[:].set_visible(False);ax.tick_params(length=0,colors=gray,labelsize=9)
ax.set_xlabel('Interaction strength',fontsize=10,color=gray,labelpad=4)
label(.67,.258,'Analytical upper bound',11,teal,True)
label(.67,.212,'Simulation results',11,orange,True)
label(.67,.157,'12,000 histories per setting',10,gray)
label(.67,.122,'at a common endpoint, u = 14.',10,gray)
label(.055,.024,'The model starts with one winding pair per direction. The bound applies to the final count in this model.',9.3,gray)
fig.savefig(OUT/'expansion-test.png')
