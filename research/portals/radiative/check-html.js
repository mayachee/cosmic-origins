// Run with Node.js after running radiative.py. Tests the page logic without a browser.
const fs=require("fs"),vm=require("vm"),assert=require("assert");
const file=fs.readFileSync(__dirname+'/radiative-mixing.html','utf8');
const entries=Array.from(file.matchAll(/id="(.*?)"/g),m=>[m[1],{value:0,checked:false,clientWidth:345,setAttribute(){}}]);
const items=Object.fromEntries(entries);
const env={window:{},document:{getElementById:id=>items[id]}};
vm.runInNewContext(file.match(/<script>([\s\S]*?)<\/script>/)[1],env);
const rows=fs.readFileSync(__dirname+'/scan.csv','utf8').trim().split(/\r?\n/).slice(1);
for(const line of rows){
 const [tev,y,gap,mass,direct,net,fit]=line.split(',').map(Number);
 items.scale.value=Math.log10(tev/2);items.y.value=y;
 items.y.oninput();
 assert(Math.abs(parseFloat(items.gap.textContent)-gap)<=.00501);
 assert(Math.abs(parseFloat(items.net.textContent)-net*1e6)<=.000501);
 assert(!items.plot.innerHTML.includes('NaN'));
 items.fit.onclick();
 assert(Math.abs(items.y.value-fit)<1e-12);
 assert(items.net.textContent.startsWith('3.600'));
 items.sym.checked=true;items.sym.oninput();
 assert(items.net.textContent==='0' && items.gap.textContent==='0.00 GeV');
 items.reset.onclick();
}
console.log('All '+rows.length+' comparisons with the CSV, inverse fits and symmetric controls passed.');
