from field import *
import matplotlib.pyplot as plt
bg,fg,muted,teal,amber,pink,grid='#091727','#F5F9FF','#BECFE1','#4CE0D2','#FFC06C','#FF99B8','#30475C'
plt.rcParams.update({'font.size':13,'text.color':fg,'xtick.color':muted,'ytick.color':muted,'axes.labelcolor':muted,'axes.spines.top':False,'axes.spines.right':False,'axes.spines.left':False,'axes.edgecolor':grid})
fig=plt.figure(figsize=(10,8.4),facecolor=bg)
def label(x,y,s,size,c=fg,bold=False):
    fig.text(x,y,s,fontsize=size,color=c,weight='bold' if bold else 'normal')
label(.059,.937,'COSMIC ORIGINS    /    39       •       HYPOTHETICAL MODEL',12,teal,True)
label(.055,.858,'When does one region stop switching?',25,fg,True)
label(.058,.80,'Each curve shows the share of regions that keep their sign from that time onward.',14,muted)
t,p4,p8,p16=np.loadtxt(base/'persistence.csv',delimiter=',',skiprows=1).T
ax=fig.add_axes([.132,.347,.814,.384],facecolor=bg)
ax.set_xlim(0,total)
ax.set_ylim(0,1.05)
ax.set_yticks([0,.25,.5,.75,1],['0%','25%','50%','75%','100%'])
ax.set_xticks([0,10,20,30,40,total],['0','10','20','30','40','46.56'])
ax.set_xlabel('Expansion since the start of inflation (e-folds)',labelpad=12)
ax.tick_params(length=0,pad=8)
ax.grid(axis='y',color=grid)
ax.axvline(shared,color=muted,linestyle='--',lw=1.4)
ax.text(shared+.55,.945,'Regions separate',color=muted,fontsize=12)
for p,c in [(p16,teal),(p8,amber),(p4,pink)]:
    ax.plot(t,p,c=c,lw=3)
ax.scatter([shared],[np.interp(shared,t,p8)],s=85,color=amber,zorder=5)
ax.annotate('25.6%',xy=(shared,.256),xytext=(6,.163),color=amber,weight='bold',arrowprops=dict(arrowstyle='-',color=amber))
for x,c,s in [(.09,pink,'Close minima'),(.38,amber,'Medium spacing'),(.70,teal,'Wide spacing')]:
    label(x,.211,'●  '+s,14,c,True)
label(.06,.125,'Half the regions settle by 9.57 e-folds in the middle example.',16,fg,True)
label(.06,.065,'The curves track individual regions. Different regions can settle on opposite signs.',13,muted)
fig.savefig(base/'field-settling.png',dpi=170)
