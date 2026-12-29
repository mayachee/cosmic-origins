from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent
ink='#16304b';gray='#425f79';jade='#00786c';orange='#bd490e'
colors=['#597792','#7750a6',jade,orange]
fig=plt.figure(figsize=(10.0,6.7),dpi=180)
def text(x,y,s,size=12,c=ink,weight='normal',align='left'):
    fig.text(x,y,s,fontsize=size,color=c,weight=weight,ha=align)
text(.045,.94,'COSMIC ORIGINS    /    TESTING SPATIAL DIMENSION',11,jade,'bold')
text(.045,.858,'Six neighbors can lead to different spaces',22,ink,'bold')
text(.045,.798,'All four networks have the same minimum energy and six bits of entanglement per point.',12,gray)
text(.045,.708,'NETWORK',10,gray,'bold')
text(.325,.708,'WITHIN 2 STEPS',10,gray,'bold')
text(.646,.708,'WITHIN 12 STEPS',10,gray,'bold')
table=list(csv.DictReader((root/'reach.csv').open()))[-4:]
for j,row in enumerate(table):
    y=.642-.10*j;c=colors[j]
    label=['Line with extra links','Sheet','Cubic grid','Two-row strip'][j]
    text(.045,y-.008,label,12,c,'bold')
    for x,scale,length,key in [(.325,37,.213,'ball_2'),(.646,2625,.225,'ball_12')]:
        n=int(row[key])
        fig.add_artist(plt.Rectangle((x,y-.015),length,.030,transform=fig.transFigure,facecolor='#edf2f5'))
        fig.add_artist(plt.Rectangle((x,y-.015),length*n/scale,.030,transform=fig.transFigure,facecolor=c))
        text(x+length+.009,y-.009,f'{n:,}',12,ink,'bold')
fig.add_artist(plt.Line2D([.045,.954],[.273,.273],transform=fig.transFigure,color='#cddbe6'))
text(.045,.214,'The two-row strip reaches more points at first.',14,orange,'bold')
text(.045,.162,'By step 12 the cubic grid reaches over six times as many.',14,jade,'bold')
text(.045,.093,'Each network contains 262,144 points. Counts include the starting point. Each column has its own scale.',10,gray)
text(.045,.048,'A step follows one link. Dimensionality describes how the number of reachable points grows over distance.',10,gray)
fig.savefig(root/'dimension-test.png')
