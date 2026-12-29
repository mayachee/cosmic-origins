from field import root
import csv,json
import matplotlib as mpl
mpl.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
def get(f):
    with open(root/(f+'.csv')) as a:return list(csv.DictReader(a))
S=get('scaling');G=get('geometries');C=get('checks')
bg='#f6f9fc';ink='#142f46';muted='#47617a';teal='#006e64';blue='#4356a0';orange='#a34d19'
fig=plt.figure(figsize=(11.2,7.25),facecolor=bg)
def lab(x,y,s,sz=12,c=ink,b=False,ha='left'):
    fig.text(x,y,s,color=c,fontsize=sz,fontweight='bold' if b else 'normal',ha=ha,va='center')
lab(.047,.932,'COSMIC ORIGINS    /    17                                  COLLECTIVE QUANTUM MODEL',11,teal,True)
lab(.047,.851,'Do more fields smooth out quantum fluctuations?',22,ink,True)
lab(.047,.787,'Averaging helps within one group. Across both groups, opposite signals keep the spread large.',13,muted)
lab(.048,.69,'Spread of the average weighted stress',12,ink,True)
lab(.719,.69,'At 65,535 field modes',12,ink,True)
ax=fig.add_axes([.118,.239,.56,.388],facecolor=bg)
for group,key,color,style in [(.5,'all_sd',orange,'-'),(0,'all_sd',blue,'--'),(.5,'branch_sd',teal,'-')]:
    rows=[s for s in S if (s['J']=='0' if not group else float(s['h'])==group)]
    X=[int(s['N']) for s in rows];Y=[float(s[key]) for s in rows]
    ax.loglog(X,Y,ls=style,c=color,lw=2.7,marker='o',ms=4.2,clip_on=False)
ax.set_xlim(7,65535);ax.set_ylim(.00064,.15)
ax.set_xticks([7,63,511,4095,65535],['7','63','511','4,095','65,535'])
ax.set_yticks([.001,.003,.01,.03,.1],['0.001','0.003','0.01','0.03','0.1'])
for a in [ax.xaxis,ax.yaxis]:a.set_minor_locator(NullLocator())
ax.tick_params(length=0,pad=8,colors=muted,labelsize=11)
ax.set_xlabel('Number of field modes',color=muted,fontsize=12,labelpad=11)
ax.grid(axis='y',c='#d8e2eb');ax.spines[:].set_visible(False)
for y,name,value,color,style in [(.59,'All interacting records','0.035908',orange,'-'),(.45,'Independent records','0.001337',blue,'--'),(.31,'Positive majority only','0.000905',teal,'-')]:
    fig.add_artist(plt.Line2D([.716,.751],[y,y],lw=3,color=color,ls=style,transform=fig.transFigure))
    lab(.761,y,name,11.5,color,True);lab(.761,y-.047,value,15,ink,True)
fig.add_artist(plt.Line2D([.047,.955],[.128,.128],lw=1,color='#c4d1db',transform=fig.transFigure))
lab(.047,.086,'Only the positive-majority group has a negative mean in this comparison. That sign favors expansion.',12,ink,True)
lab(.047,.039,'Model units   •   Standard deviation on the fixed reference geometry   •   Both axes use logarithmic scales',10.5,muted)
fig.savefig(root/'field-fluctuations.png',dpi=180)
if (root/'lab.template').exists():
    data=[S,G,C[236:266]]
    (root/'collective-lab.html').write_text((root/'lab.template').read_text().replace('@DATA@',json.dumps(data,separators=(',',':'))))
