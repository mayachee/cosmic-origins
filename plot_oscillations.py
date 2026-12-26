"""Render the two histories as SVG, without extra plotting dependencies."""
from pathlib import Path
from xml.etree import ElementTree as ET
from oscillations import P, nonlinear

svg = ET.Element("svg", {"xmlns":"http://www.w3.org/2000/svg","viewBox":"0 0 940 692",
    "width":"940","height":"692","font-family":"Segoe UI,Arial,sans-serif","fill":"#15304a"})
ET.SubElement(svg,"title").text="Two histories of the oscillating scalar model"
ET.SubElement(svg,"rect",width="940",height="692",fill="#f7fafc")


def label(x,y,value,size=15,anchor="start",bold=False):
    ET.SubElement(svg,"text",{"x":str(x),"y":str(y),"font-size":str(size),
        "text-anchor":anchor,"font-weight":"bold" if bold else "normal"}).text=value


def panel(top,title,xlabel,xs,ys,points,color):
    def X(x):
        return 96+782*(x-xs[0])/(xs[-1]-xs[0])
    def Y(y):
        return top+166*(ys[-1]-y)/(ys[-1]-ys[0])
    label(46,top-23,title,18,bold=True)
    for y in ys:
        label(80,Y(y)+5,str(y),14,"end")
        ET.SubElement(svg,"path",d=f"M96 {Y(y)}h782",stroke="#cbd8e1")
    for x in xs:
        label(X(x),top+190,str(x),14,"middle")
    label(487,top+216,xlabel,15,"middle")
    coords = " ".join(f"{X(x):.2f},{Y(y):.2f}" for x,y in points)
    ET.SubElement(svg,"polyline",{"points":coords,"fill":"none","stroke":color,"stroke-width":"2.4"})


label(45,47,"When do the cycles end?",29,bold=True)
label(45,77,"Two numerical runs with different initial scalar velocities. Each starts at a bounce.",17)
r = nonlinear(.001,100,2e-12)
panel(145,"+0.001    /    Minimum radius at each bounce","Bounce number",
      range(0,101,20),[.990,.995,1,1.005,1.01],enumerate(r.y_events[0][:,0]),"#00736d")
r = nonlinear(.002,100,2e-12)
panel(439,"+0.002    /    Radius during the final cycles and escape","Time in reference periods",
      range(43,51),[1,2,3,4,5,6,7],((x,y) for x,y in zip(r.t/P,r.y[0]) if 43<=x<=50 and y<=7),"#b3441e")
ET.ElementTree(svg).write(Path(__file__).with_name("oscillations.svg"),encoding="utf-8")
