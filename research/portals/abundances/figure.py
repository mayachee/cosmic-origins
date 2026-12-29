"""Optional summary graphic for the calculated sensitivity scan."""
import csv
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import NullLocator
import numpy as np
root=Path(__file__).parent
def read(path):
    with (root/path).open() as f:
        return [{k:float(v) for k,v in row.items()} for row in csv.DictReader(f)]
rows=read('mixing.csv')
x=np.array([r['eps'] for r in rows])/rows[0]['eps']
y=np.array([r['YB'] for r in rows])/rows[0]['YB']
z=np.array([r['sigma_Ar_cm2'] for r in rows])/rows[0]['sigma_Ar_cm2']
navy,gray,bg,teal,red='#112842','#435773','#F8FAFB','#007466','#A64118'
mpl.rcParams.update({'font.family':'DejaVu Sans','font.size':11,'text.color':navy,
                    'xtick.color':gray,'ytick.color':gray,'axes.labelcolor':gray})
fig,ax=plt.subplots(1,2,figsize=(11.4,5.5),facecolor=bg)
fig.subplots_adjust(left=.094,right=.966,top=.69,bottom=.24,wspace=.295)
fig.text(.036,.93,'COSMIC ORIGINS     /     DARK MATTER     /     MODEL TEST',size=10,color=teal,weight='bold')
fig.text(.036,.84,'One mixing parameter, two different effects',size=22,weight='bold')
fig.text(.036,.775,'Each panel compares five simulated universes to the weakest mixing case. The vertical scales differ.',size=11,color=gray)
for axis,vals,col,title in zip(ax,[y,z],[teal,red],['Baryon yield  ·  change in percent','Argon cross section  ·  relative size']):
    axis.set_title(title,loc='left',fontsize=12,pad=10,weight='bold',color=col)
    axis.set_facecolor(bg)
    axis.spines[['top','left','right']].set_visible(False)
    axis.spines['bottom'].set_color('#CFD9DD')
    axis.set_xscale('log')
    axis.set_xticks([1,2,3,5,10],['1×','2×','3×','5×','10×'])
    axis.set_xlim(.95,11.5)
    axis.xaxis.set_minor_locator(NullLocator())
    axis.tick_params(length=0,pad=7)
    axis.grid(axis='y',color='#DBE4E9')
    axis.set_xlabel('Photon mixing relative to the first case',fontsize=10,labelpad=10)
ax[0].plot(x,(y-1)*100,'o-',linewidth=2,color=teal)
ax[0].set_yticks([0,-.04,-.08,-.12],['0%','−0.04%','−0.08%','−0.12%'])
ax[0].set_ylim(-.14,.01)
ax[1].plot(x,z,'o-',linewidth=2,color=red)
ax[1].set_yscale('log')
ax[1].set_yticks([1,3,10,30,100],['1×','3×','10×','30×','100×'])
ax[1].yaxis.set_minor_locator(NullLocator())
ax[1].set_ylim(.78,125)
fig.text(.036,.086,'Increasing the mixing tenfold lowers the baryon yield by 0.124% and raises the cross section 100-fold.',fontsize=11,weight='bold')
fig.text(.036,.035,'Illustrative model with fixed decay bias and dark coupling. Lines connect simulations. The argon estimate assumes proton-only scattering.',fontsize=9,color=gray)
fig.savefig(root/'comparison.png',dpi=155)
