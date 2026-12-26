"""Generate a plot comparing backreaction and the matched control."""
from pathlib import Path
from xml.etree import ElementTree as ET
from quantum_cycle import evolve,P
from math import log10, pi

hist,run=evolve(tol=2e-12)
_,control=evolve(scheme='control')
print('First return above earlier kinetic density scale:',
      next(i for i,(t,a,r,p,n) in enumerate(hist) if
           n*(1+(.76*a)**2)**.5/(2*pi**2*1000**2*a**4)>2e-6))
svg=ET.Element("svg",{"xmlns":"http://www.w3.org/2000/svg","viewBox":"0 0 980 688",
    "width":"980","height":"688","font-family":"Segoe UI,Arial,sans-serif","fill":"#112945"})
ET.SubElement(svg,"title").text="A resonant mode changes the evolution of the model"
ET.SubElement(svg,"rect",width="980",height="688",fill="#f8fafc")


def text(x,y,value,size=15,anchor="start",bold=False):
    ET.SubElement(svg,"text",{"x":str(x),"y":str(y),"font-size":str(size),
        "text-anchor":anchor,"font-weight":"bold" if bold else "normal"}).text=value


def panel(y,title,xs,ys,ticks,lines):
    def X(t):
        return 110+810*(t-xs[0])/(xs[-1]-xs[0])
    def Y(a):
        return y+165*(ys[-1]-a)/(ys[-1]-ys[0])
    text(45,y-22,title,18,bold=True)
    for level,label in zip(ys,ticks):
        text(94,Y(level)+4,label,14,"end")
        ET.SubElement(svg,"path",d=f"M110 {Y(level)}h810",stroke="#cedae5")
    for t in xs:
        text(X(t),y+188,str(t),14,"middle")
    for color,data in lines:
        coords=" ".join(f"{X(t):.2f},{Y(a):.2f}" for t,a in data if xs[0]<=t<=xs[-1])
        ET.SubElement(svg,"polyline",{"points":coords,"fill":"none","stroke":color,"stroke-width":"2.6"})


text(45,46,"Repeated bounces amplify a quantum mode",29,bold=True)
text(45,77,"One conformally coupled oscillator in a closed model. The geometry responds to its mean energy and pressure.",16)
panel(149,"Mean occupation at successive minima   /   logarithmic scale",[0,20,40,60,80,85],
      [-3,0,3,6],["0.001","1","1,000","1,000,000"],
      [("#b74520",[(t,log10(n)) for t,a,r,p,n in hist[1:]])])
text(510,365,"Elapsed time in reference periods",15,"middle")
panel(449,"Radius in the final cycles   /   detail around the transition",list(range(77,86)),
      [.8,1.2,1.6,2,2.4],["0.8","1.2","1.6","2.0","2.4"],
      [(color,zip(s.t/P,s.y[0])) for color,s in [("#047780",control),("#b74520",run)]])
for color,x,label in [("#047780",110,"Control with ground energy only"),("#b74520",515,"With excitation energy and pressure")]:
    ET.SubElement(svg,"path",d=f"M{x} 663h26",stroke=color,**{"stroke-width":"3"})
    text(x+35,668,label)
ET.ElementTree(svg).write(Path(__file__).with_name("quantum_cycle.svg"),encoding="utf-8")
