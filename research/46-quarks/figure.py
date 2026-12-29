"""Display paired tests of a hypothetical two-field interaction."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from match import *
navy='#081527'
muted='#bed0e8'
white='#f7fbff'
mint='#52e4c9'
gold='#ffca70'
pink='#f29ac1'
line='#30465f'
plt.rcParams.update({'font.family':'DejaVu Sans','text.color':white,
    'axes.facecolor':navy,'axes.labelcolor':muted,'axes.edgecolor':line,
    'xtick.color':muted,'ytick.color':muted,'font.size':11})
fig=plt.figure(figsize=(11,8.5),dpi=165,facecolor=navy)
def label(x,y,s,size,c=white,bold=False,align='left'):
    fig.text(x,y,s,fontsize=size,color=c,va='center',weight='bold' if bold else 'normal',ha=align)
label(.06,.945,'COSMIC ORIGINS    /    46                         QUARK CP VIOLATION',11,mint,True)
label(.058,.872,'Same quark measurements, opposite results',23,white,True)
label(.06,.815,'The two-field model adds a coupling q. Its sign controls which regions favor matter.',13,muted)
label(.06,.739,'Fraction of 8,192 regions',13,white,True)
label(.394,.739,'●   All matter',12,mint,True)
label(.579,.739,'●   Mixed',12,gold,True)
label(.746,.739,'●   All antimatter',12,pink,True)
a=fig.add_axes([.123,.33,.8,.363])
q=np.linspace(-.021,.021,501)
vals=np.array([signs('base',.01*r*flat) for r in q])/len(fields['base'])
for j,c in enumerate([mint,pink,gold]):
    a.plot(q,vals[:,j],lw=3,color=c)
    for b in [-.01,0,.01]:
        v=signs('base',b*.01*flat)[j]/len(fields['base'])
        a.scatter(b,v,color=c,ec=navy,lw=1.2,s=78,zorder=5)
a.set_ylim(-.03,1.03)
a.set_xlim(-.021,.021)
a.set_yticks([0,.25,.5,.75,1],['0%','25%','50%','75%','100%'])
a.set_xticks([-.02,-.01,0,.01,.02],['−0.02','−0.01','0','+0.01','+0.02'])
a.set_xlabel('Assumed coupling q',labelpad=7)
a.spines[['top','right']].set_visible(False)
a.grid(color=line,lw=.85)
a.set_axisbelow(True)
a.tick_params(length=0,pad=8)
for i,(v,t,c) in enumerate([('89.2%','All antimatter at −0.01',pink),('37.6%','All matter at zero',white),('88.9%','All matter at +0.01',mint)]):
    label(.2+i*.30,.192,v,21,c,True,'center')
    label(.2+i*.30,.147,t,11,muted,False,'center')
label(.06,.082,'Each region has 2,109 sampled points. “All matter” means every sampled point favors a matter excess.',11,muted)
label(.06,.045,'The two heavy fields and the value p = 0.01 are hypothetical. The curves are model results.',11,muted)
fig.savefig(out/'quark-test.png')
