from scale import root,np,json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import PercentFormatter
navy='#122d45';teal='#00695f';rust='#ac4618';gray='#496477';bg='#f8fbfc'
data=json.loads((root/'lab-data.json').read_text())
fig=plt.figure(figsize=(11.7,7.5),facecolor=bg)
def lab(x,y,s,z=12,c=navy,b=False,ha='left'):
    fig.text(x,y,s,fontsize=z,color=c,weight='bold' if b else 'normal',ha=ha,va='center')
lab(.061,.93,'COSMIC ORIGINS   /   22                                     QUANTUM GEOMETRY',11,teal,True)
lab(.061,.85,'Does a smaller universe favor a reliable memory?',21.3,navy,True)
lab(.061,.77,'Both curves use the same model. What changes is which sizes we select before writing one bit.',12.4,gray)
ax=fig.add_axes([.12,.293,.813,.35],facecolor=bg)
ax.set_ylim(.477,.975);ax.set_xlim(0,.5)
ax.set_yticks([.5,.6,.7,.8,.9]);ax.yaxis.set_major_formatter(PercentFormatter(1,0))
ax.grid(axis='y',color='#dce6ee',zorder=0)
ax.set_xticks(np.arange(0,.51,.1));ax.tick_params(length=0,pad=7,labelsize=11,colors=gray)
ax.spines[:].set_visible(False)
ax.axhline(.5,color=gray,ls=':',lw=1.3)
s=data['states0']
for key,col,title in [('point',rust,'Only sizes very near Q'),('window',teal,'Every size up to Q')]:
    y=np.array([s['zero']]+s[key][:500])[:,2]
    ax.plot(np.arange(501)/1000,y,color=col,lw=2.7,label=title)
    v=y[80]
    ax.scatter(.08,v,c=col,s=42,zorder=4)
    ax.annotate(f'{v:.2%}',xy=(.08,v),xytext=((.113,v+.04) if key=='point' else (.012,v+.082)),color=col,fontsize=11.5,weight='bold',arrowprops=dict(arrowstyle='-',color=col,lw=1))
ax.legend(ncol=2,loc='lower center',bbox_to_anchor=(.5,1.012),frameon=False,fontsize=11.5,labelcolor=navy)
ax.set_xlabel('Scale factor Q in oscillator units',color=gray,labelpad=9,fontsize=12)
ax.set_ylabel('Best readout accuracy',color=gray,labelpad=9,fontsize=12)
lab(.061,.165,'The dots mark Q = 0.08. The narrow selection is much more accurate, but accepts far fewer states.',11.7,navy,True)
lab(.061,.103,'Guessing gives 50%. For every threshold up to one oscillator unit, the green curve stays below 56%.',11,gray)
lab(.061,.046,'Closed radiation model   •   Equal state weights   •   Neumann boundary   •   The value at zero is a limit',10.3,gray)
fig.savefig(root/'size-and-memory.png',dpi=180)
if (root/'lab.template').exists():
    (root/'scale-lab.html').write_text((root/'lab.template').read_text().replace('@DATA@',(root/'lab-data.json').read_text()))
