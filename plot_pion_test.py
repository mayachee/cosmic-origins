"""Make a kinematic and exposure comparison from the benchmark constants."""
from xml.etree import ElementTree as ET
from pathlib import Path
from math import log10
from pion_test import PROTON, PION, kinematics, scale, expectation

svg=ET.Element("svg",{"xmlns":"http://www.w3.org/2000/svg","width":"960","height":"610",
    "viewBox":"0 0 960 610","font-family":"Segoe UI, Arial, sans-serif","fill":"#122f44"})
ET.SubElement(svg,"title").text="Free-proton pion momenta and approximate raw interactions in 484 kiloton years"
ET.SubElement(svg,"rect",width="960",height="610",fill="#f6fafb")


def label(x,y,s,size=16,anchor="start",bold=False):
    ET.SubElement(svg,"text",{"x":str(x),"y":str(y),"font-size":str(size),
        "text-anchor":anchor,"font-weight":"bold" if bold else "normal"}).text=s


def line(x,y,x1,y1,color="#b3c7d2",width=1):
    ET.SubElement(svg,"path",{"d":f"M{x} {y}L{x1} {y1}","stroke":color,"stroke-width":str(width)})


label(42,45,"A different pion momentum, a very small signal",28,bold=True)
label(42,79,"Free protons at rest   /   Pion momentum in MeV/c",17,bold=True)
for j in range(6):
    x=84+155*j
    line(x,116,x,230)
    label(x,252,str(200*j),14,"middle")
line(84,230,859,230)
for p,y,name,color in [((PROTON**2-PION**2)/(2*PROTON),144,"Neutrino decay channel","#657f90"),
                       (kinematics()[1],200,"Dark matter benchmark","#08716d")]:
    x=84+775*p
    line(84,y,x,y,color,5)
    ET.SubElement(svg,"circle",cx=str(x),cy=str(y),r="6",fill=color)
    label(96,y-12,name)
    label(x+16,y+5,f"{p*1000:.1f}",17,bold=True)
label(42,301,"Expected interactions before cuts   /   484 kiloton-years of water",17,bold=True)
for j in range(-4,4):
    y=542-30*(j+4)
    line(110,y,880,y,"#829da8" if j==0 else "#d5e1e6")
    label(99,y+5,f"{10**j:g}",13,"end")
def xcoord(lam):
    return 110+770*log10(lam)/log10(13)
def ycoord(lam):
    return 542-30*(log10(expectation(lam)[1])+4)
values=[1+12*i/200 for i in range(201)]
ET.SubElement(svg,"polyline",{"points":" ".join(f"{xcoord(l):.2f},{ycoord(l):.2f}" for l in values),
    "fill":"none","stroke":"#08716d","stroke-width":"3"})
for l in [1,2,3,5,8,13]:
    label(xcoord(l),562,str(l),14,"middle")
for l,t in [(scale()*expectation(scale())[1]**(1/6),"One expected interaction at 2.87 TeV"),(scale(),"Benchmark at 11.27 TeV")]:
    x,y=xcoord(l),ycoord(l)
    ET.SubElement(svg,"circle",cx=str(x),cy=str(y),r="5",fill="#b64221")
    label(x+16 if l<3 else x-16,y-12 if l<3 else y+15,t,15,"start" if l<3 else "end",True)
label(490,592,"Effective interaction scale in TeV   /   Logarithmic axes",15,"middle")
ET.ElementTree(svg).write(Path(__file__).with_name("pion_test.svg"),encoding="utf-8")
