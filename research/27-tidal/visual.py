from tidal import *
from pathlib import Path
import json
import matplotlib.pyplot as plt
import matplotlib as mpl
from matplotlib.patches import Circle
data=np.loadtxt('response.csv',delimiter=',',skiprows=1).reshape(-1,4,4)
rows=[[row[0,0],*row[:,2]] for row in data]
rows=sorted(rows,key=lambda r: 12.01+[1/128,peak,zero].index(r[0]) if r[0] in [1/128,peak,zero] else r[0])
Path('tidal-lab.html').write_text(Path('lab.template').read_text().replace('@TABLE@',json.dumps(rows)))
teal='#00766c'
rust='#b94b1a'
navy='#142e45'
muted='#476174'
f=plt.figure(figsize=(11,7.6),facecolor='#f5f9fb')
def label(x,y,s,size=12,c=navy,b=False,align='left'):
    f.text(x,y,s,fontsize=size,color=c,weight='bold' if b else 'normal',va='center',ha=align)
label(.055,.95,'COSMIC ORIGINS    /    27      •      LOCAL GRAVITY',11,teal,True)
label(.055,.885,'When does a wave leave a local signal?',24,navy,True)
label(.055,.83,'Each circle is the same detector. Colors show opposite signs of the tide at one instant.',12,muted)
for pos,y,txt,sub in [(.19,.1,'Long wave','Very weak tide'),(.50,peak,'First peak','Strong response'),(.81,zero,'Cancellation','Zero weighted average')]:
    a=f.add_axes([pos-.075,.57,.15,.22])
    z=np.linspace(-1,1,500)
    im=a.imshow(np.tile(np.cos(z*y),(500,1)),extent=(-1,1,-1,1),vmin=-1,vmax=1,cmap=mpl.colors.LinearSegmentedColormap.from_list('tide',[rust,'#fff',teal]))
    C=Circle((0,0),.995,fill=False,color=navy,lw=1.5)
    im.set_clip_path(C.get_path(),C.get_transform()+a.transData)
    a.add_patch(C)
    a.axis('off')
    label(pos,.541,txt,13,navy,True,'center')
    label(pos,.506,sub,11,muted,False,'center')
label(.055,.45,'Signed detector response',13,navy,True)
label(.42,.45,'One instant',11,teal,True)
label(.60,.45,'Average as the scale factor doubles',11,rust,True)
a=f.add_axes([.091,.148,.845,.266])
a.axhline(0,color='#98aeba')
a.grid(axis='y',color='#dfebee')
for j,c,ls in [(1,teal,'-'),(3,rust,'--')]:
    a.plot([r[0] for r in rows[:1201]],[r[j] for r in rows[:1201]],lw=2.8,c=c,ls=ls)
a.set_xlim(0,12)
a.set_ylim(-2.5,5.15)
a.set_xticks(range(13))
a.set_yticks([-2,0,2,4])
a.tick_params(length=0,pad=6,colors=muted,labelsize=11)
for s in a.spines.values():s.set_visible(False)
for x in [.1,peak,zero]:a.scatter(x,gain(x),color=teal,edgecolor='white',s=65,zorder=5)
a.scatter(zero,time_gain(zero,2),color=rust,edgecolor='white',s=65,zorder=5)
a.axvline(zero,color='#91a5b1',ls=':',lw=1.5)
label(.51,.08,'Initial 2πR / wavelength      →      shorter waves',12,navy,False,'center')
label(.51,.029,'Each circle uses its own color scale. The graph includes the strength of the tide and the detector weighting.',10,muted,False,'center')
f.savefig('tidal-response.png',dpi=180)
