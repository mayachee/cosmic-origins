"""Plot exact transfer fractions against scale factor for the late-onset case."""
from pathlib import Path
from xml.etree import ElementTree as ET
from math import pow

svg=ET.Element("svg",{"xmlns":"http://www.w3.org/2000/svg","viewBox":"0 0 960 520",
    "width":"960","height":"520","font-family":"Segoe UI,Arial,sans-serif","fill":"#102b43"})
ET.SubElement(svg,"title").text="Relative shares in the decaying vacuum and radiation sector"
ET.SubElement(svg,"rect",width="960",height="520",fill="#f8fafc")


def label(x,y,value,size=16,anchor="start",bold=False):
    ET.SubElement(svg,"text",{"x":str(x),"y":str(y),"font-size":str(size),
        "text-anchor":anchor,"font-weight":"bold" if bold else "normal"}).text=value


def X(x):
    return 100+795*(x-1)


def Y(f):
    return 415-271*f


label(45,48,"How quickly could radiation take over?",28,bold=True)
label(45,79,"Exact shares of the two exchanging components under the assumed decay law.",17)
for value in (0,.25,.5,.75,1):
    label(83,Y(value)+6,f"{value:.0%}",15,"end")
    ET.SubElement(svg,"path",d=f"M100 {Y(value)}h795",stroke="#c9d7df")
for tick in range(11):
    v=1+.1*tick
    label(X(v),445,f"{v:.1f}",15,"middle")
for color,rad in [("#156e74",True),("#ac411b",False)]:
    points=[]
    for j in range(401):
        x=1+j/400
        f=1/(2*x**4-1)
        points.append(f"{X(x):.2f},{Y(1-f if rad else f):.2f}")
    ET.SubElement(svg,"polyline",{"points":" ".join(points),"fill":"none","stroke":color,"stroke-width":"3.5"})
    label(625 if rad else 390,128 if rad else 388,"Radiation" if rad else "Vacuum energy",18,bold=True)
    svg[-1].set("fill",color)
cross=X(pow(1.5,.25))
ET.SubElement(svg,"path",{"d":f"M{cross} {Y(.5)}V415","stroke":"#536578","stroke-dasharray":"5 4"})
ET.SubElement(svg,"circle",cx=str(cross),cy=str(Y(.5)),r="5",fill="#102b43")
label(cross+25,Y(.5)-12,"Equal shares after 10.7% expansion",17,bold=True)
label(499,488,"Radius divided by its value when decay begins",17,"middle")
ET.ElementTree(svg).write(Path(__file__).with_name("reheat.svg"),encoding="utf-8")
