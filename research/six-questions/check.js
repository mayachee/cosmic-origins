const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync(__dirname+'/six-questions.html','utf8');
const parts=Array.from(html.matchAll(/id="(.*?)"/g),m=>[m[1],{value:0,setAttribute(k,v){this[k]=v}}]);
const els=Object.fromEntries(parts);
assert(parts.length===Object.keys(els).length);
for (let x of html.matchAll(/href="#([^"]+)"/g))assert(x[1] in els);
els.number.value=2;
vm.runInNewContext(html.match(/<script>([\s\S]*?)<\/script>/)[1],{document:{getElementById:id=>els[id]}});
for (let i=1;i<=5;i++){
  els.number.value=i;els.number.oninput();
  assert(Math.abs(parseFloat(els.mass.textContent)-5.026446428571428/i)<.00501);
}
for(let i=0;i<=360;i++){
  els.phase.value=i;els.phase.oninput();
  assert(Math.abs(parseFloat(els.chance.textContent)-100*Math.cos(Math.PI*i/360)**2)<.05001);
  assert(els.marker.cx>=119 && els.marker.cx<=326 && els.marker.cy>=16 && els.marker.cy<=100);
}
console.log("All interactive values and page anchors passed.");
