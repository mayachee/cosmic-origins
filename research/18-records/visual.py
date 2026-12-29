from records import root
import matplotlib as mpl
mpl.use('Agg')
from matplotlib import pyplot as plt
from matplotlib.ticker import NullLocator
import csv,json
def read(name):
    with (root/(name+'.csv')).open() as f:return [{k:(float(v) if k not in ['outcome','flux','method','compact'] and v else v) for k,v in r.items()} for r in csv.DictReader(f)]
R=read('fragments')
navy='#132e47';teal='#006c64';slate='#47617a';rust='#994913';bg='#f6f9fc'
fig=plt.figure(figsize=(11.6,7.1),facecolor=bg)
def lab(x,y,s,sz=12,c=navy,b=False):
 fig.text(x,y,s,va='center',fontsize=sz,color=c,weight='bold' if b else 'normal')
lab(.052,.937,'COSMIC ORIGINS    /    18                                     INTERNAL QUANTUM RECORDS',11,teal,True)
lab(.052,.85,'How much of the system reveals its state?',24,navy,True)
lab(.052,.777,'Each field casts one vote about the majority sign. Strong interactions make those votes informative.',13,slate)
lab(.052,.684,'Chance of identifying the majority correctly',12,navy,True)
ax=fig.add_axes((.115,.26,.55,.365),facecolor=bg)
for j,c,ls in [(0,rust,'--'),(1,teal,'-')]:
 rows=[r for r in R if r['J']==j]
 ax.semilogx([r['fragment'] for r in rows],[100*(1-r['field_error']) for r in rows],color=c,ls=ls,lw=2.7,marker='o',ms=4)
ax.set_ylim(46,105);ax.set_xlim(.95,1100)
ax.set_xticks([1,3,10,30,100,300,1000],['1','3','10','30','100','300','1,000'])
ax.set_yticks([50,60,70,80,90,100],[str(i)+'%' for i in range(50,101,10)])
ax.tick_params(colors=slate,labelsize=11,length=0,pad=7)
ax.xaxis.set_minor_locator(NullLocator());ax.spines[:].set_visible(False)
ax.grid(axis='y',color='#d7e0e9')
ax.set_xlabel('Number of field modes sampled (log scale)',labelpad=12,fontsize=12,color=slate)
ax.axvline(601,color='#8194a3',lw=1.1,ls=':',zorder=0)
lab(.71,.684,'601 of 65,535 modes',12,navy,True)
for y,j,title,c in [(.577,1,'Coupled records',teal),(.382,0,'Independent records',rust)]:
 r=next(r for r in R if r['fragment']==601 and r['J']==j)
 lab(.71,y,title,13,c,True);lab(.71,y-.07,f"{100*(1-r['field_error']):.3f}%",23,c,True)
fig.add_artist(plt.Line2D([.05,.95],[.135,.135],color='#c3d3e2',transform=fig.transFigure))
lab(.052,.092,'Both signs still have equal weight. A reliable record does not choose which outcome occurs.',12,navy,True)
lab(.052,.044,'Model calculation   •   Field measurements only   •   A random guess succeeds 50% of the time',11,slate)
fig.savefig(root/'record-accuracy.png',dpi=180)
if (root/'lab.template').exists():
 d=[R,read('pointer'),[r for r in read('response')[354:] if r['method']=='DOP853']]
 (root/'records-lab.html').write_text((root/'lab.template').read_text().replace('@data@',json.dumps(d,separators=(',',':'))))
