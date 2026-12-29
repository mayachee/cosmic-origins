import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from pathlib import Path
import csv
root=Path(__file__).resolve().parent
rows=list(csv.DictReader((root/'interventions.csv').open()))[:5]
ink='#142d46';gray='#425d74';teal='#00756b';orange='#b24919';light='#ebf1f5'
fig=plt.figure(figsize=(9,6.3),dpi=175)
def label(x,y,s,size=11,c=ink,bold=False,align='left'):
    fig.text(x,y,s,ha=align,fontsize=size,color=c,weight='bold' if bold else 'normal')
def bar(x,y,w,h,c):
    fig.add_artist(plt.Rectangle((x,y),w,h,transform=fig.transFigure,facecolor=c))
label(.05,.937,'COSMIC ORIGINS    /    REVERSIBLE STRING REACTIONS',10,teal,True)
label(.05,.847,'Does the model return to three directions?',20,ink,True)
label(.05,.783,'At each test time, select histories with three directions free of winding. Compare their final',11,gray)
label(.05,.744,'outcomes with and without a forced fourth release.',11,gray)
label(.05,.661,'Model time',10,gray,True)
label(.235,.661,'Ended at three if left alone',10.5,teal,True)
label(.622,.661,'Returned to three after release',10.5,orange,True)
for i,row in enumerate(rows):
    y=.587-i*.089
    label(.052,y,'u = '+str(int(float(row['u']))),12,ink,True)
    for x,key,col in [(.235,'base_share',teal),(.622,'return_share',orange)]:
        v=float(row[key])
        bar(x,y-.002,.225,.028,light)
        bar(x,y-.002,.225*v,.028,col)
        label(x+.237,y,str(round(100*v,2))+'%' if v else '0%',10,col,True)
bar(.05,.178,.90,.002,'#ccdae3')
label(.05,.118,'At u = 14, zero of 3,195 perturbed histories returned to three. Rare returns remain possible.',10.5,ink,True)
label(.05,.067,'Both columns use a 0–100% scale. Each row selects its own group from the same 12,000 histories.',9.5,gray)
label(.05,.028,'Interaction strength 0.8. The clock u measures a change in the shifted dilaton, in model units.',9.5,gray)
fig.savefig(root/'return-test.png')
