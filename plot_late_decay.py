"""Recreate the decay history with the same round inputs as the worked example."""
from pathlib import Path
from xml.etree import ElementTree as ET
from late_decay import supply, evolve, MS, TI, Y_TARGET
import numpy as np

r = 4*MS*supply(2e-6)/(3*TI)
Y, dark, D, solution = evolve(ratio=r)
print('ratio, visible, dark, entropy factor', r, Y, dark, D)
assert np.isclose(Y,8.80451e-11,rtol=1e-5,atol=0.)
assert Y == -dark
u=np.geomspace(.001,10,350)
_,R,b,d=solution.sol(u)
yield_units=b/(R**.75*1e-11)
svg=ET.Element('svg',{'xmlns':'http://www.w3.org/2000/svg','viewBox':'0 0 950 530',
    'width':'950','height':'530','font-family':'Segoe UI, Arial, sans-serif','fill':'#132e44'})
ET.SubElement(svg,'title').text='Signed visible and dark baryon charges per entropy in a late decay model'
ET.SubElement(svg,'rect',width='950',height='530',fill='#f7fafc')


def label(x,y,s,size=16,anchor='start',bold=False,color='#132e44'):
    ET.SubElement(svg,'text',{'x':str(x),'y':str(y),'font-size':str(size),
        'text-anchor':anchor,'font-weight':'bold' if bold else 'normal','fill':color}).text=s


def X(t):
    return 89+201*(np.log10(t)+3)


def Ypos(v):
    return 283-15*v


label(45,46,'One decay process leaves two opposite charge excesses',26,bold=True)
label(45,78,'Net baryon number per entropy density, in units of 10 to the power -11. Model calculation.',16)
for y in (-10,-5,0,5,10):
    ET.SubElement(svg,'path',d=f'M89 {Ypos(y)}h804',stroke='#768392' if y==0 else '#cbd8e1')
    label(72,Ypos(y)+5,str(y),14,'end')
for x in [.001,.01,.1,1,10]:
    label(X(x),462,str(x),15,'middle')
for sign,c in [(1,'#096e77'),(-1,'#ae461b')]:
    points=' '.join(f'{X(t):.2f},{Ypos(sign*v):.2f}' for t,v in zip(u,yield_units))
    ET.SubElement(svg,'polyline',{'points':points,'fill':'none','stroke':c,'stroke-width':'3.4'})
    label(450,Ypos(sign*8.8)+5,'Visible  +8.80' if sign==1 else 'Dark  -8.80',18,'start',True,c)
label(490,506,'Time since the 20 GeV starting point, in source lifetimes (log scale)',16,'middle')
ET.ElementTree(svg).write(Path(__file__).with_name('late_decay.svg'),encoding='utf-8')
