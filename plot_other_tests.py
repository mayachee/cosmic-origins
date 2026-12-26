"""Draw the recoil and mixing comparisons using other_tests.py."""
from math import log10
from pathlib import Path
from xml.etree.ElementTree import Element, SubElement, ElementTree, parse
from other_tests import (AR, XE, ideal, EPS, TD, TI, inverse_limit, thermal_scale)

root = Element('svg', xmlns='http://www.w3.org/2000/svg', width='1100',
               height='760', viewBox='0 0 1100 760')
SubElement(root,'title').text = 'Which detector could test a 2.51 GeV dark particle?'
bg,ink,muted,grid,ar,xe = '#fcfaf5','#13293d','#43596a','#d4dadd','#007565','#885297'


def rect(x,y,w,h,color):
    SubElement(root,'rect',x=str(x),y=str(y),width=str(w),height=str(h),fill=color)


def label(x,y,s,size=17,c=ink,bold=False,anchor='start'):
    t = SubElement(root,'text',x=str(x),y=str(y),fill=c)
    t.set('style',f'font: {700 if bold else 400} {size}px Arial, sans-serif')
    t.set('text-anchor',anchor)
    t.text = s


def point(x,y,c):
    SubElement(root,'circle',cx=str(x),cy=str(y),r='7',fill=c,stroke=bg,
               **{'stroke-width':'2'})


rect(0,0,1100,760,bg)
label(54,48,'How a 2.51 GeV dark particle could leave a signal',32,ink,True)
label(55,82,'Two hypothetical species, one mass. Both scatter through a 1 GeV vector with photon mixing of 3.6 parts per million.',17,muted)
label(55,136,'01   Nuclear recoils above a common energy cut',23,ink,True)
label(55,165,'Ideal collisions per tonne-year',16,muted)
for i,(cut,y) in enumerate([(.2,195),(.33,267),(.5,339)]):
    label(55,y+25,f'{cut:.2f} keV',18,ink,True)
    for t,c,n,dy in [(AR,ar,'Argon',0),(XE,xe,'Xenon',27)]:
        v = ideal(t,cut)
        w = v*.184
        label(180,y+10+dy,n,17,c,True)
        rect(251,y-4+dy,w,16,c)
        label(263+w,y+10+dy,f'{v:,.0f}',17,c,True)
label(55,419,'A higher cut removes most xenon recoils. Real detectors have different efficiencies, thresholds and backgrounds.',17,muted)
rect(55,448,990,1,grid)
label(55,491,'02   Which mixing strengths could argon test?',23,ink,True)
label(55,520,'Photon mixing in parts per million, on a logarithmic scale. The bands span two models of detector response.',17,muted)
def x(ppm):
    return 90+457*log10(ppm/.1)
rect(90,602,915,2,muted)
for v in [.1,.2,.5,1,2,5,10]:
    rect(x(v),598,1,11,ink)
    label(x(v),631,str(v),15,muted,False,'middle')
for a,b,c in [(3.5e-45,5e-45,ar),(2.7e-43,4.5e-43,xe)]:
    left,right = [x(inverse_limit(AR,z)*1e6) for z in (a,b)]
    rect(left,590,right-left,25,c)
point(x(EPS*1e6),603,ink)
label(426,574,'DarkSide-20k forecast',17,ar,True,'middle')
label(985,574,'DarkSide-50 limit',17,xe,True,'end')
label(x(EPS*1e6)-5,574,'Model',17,ink,True,'end')
for t in (TD,TI):
    xx = x(thermal_scale(t)*1e6)
    rect(xx,645,2,14,muted)
    label(xx,684,f'Contact estimate at {t:g} GeV',16,muted,False,'middle')
label(55,732,'Approximate 90% exclusion curves from DarkSide, arXiv 2511.13629, Figs. 7 and 8. A forecast is not a detection.',16,muted)
out = Path(__file__).with_name('other_tests.svg')
ElementTree(root).write(out,encoding='utf-8',xml_declaration=True)
assert parse(out).getroot().tag.endswith('svg')
