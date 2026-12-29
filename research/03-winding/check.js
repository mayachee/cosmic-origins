const fs=require('fs'),vm=require('vm'),assert=require('assert');
const read=file=>fs.readFileSync(__dirname+'/'+file,'utf8');
let s=read('winding-lab.html');
let items=Object.fromEntries(Array.from(s.matchAll(/id="(.*?)"/g),m=>[m[1],{value:0}]));
items.width.value=.01;items.radius.value=2;
const context={document:{getElementById:key=>items[key]}};
vm.runInNewContext(s.match(/<script>([\s\S]*?)<\/script>/)[1],context);
let lines=read('stopping.csv').trim().split(/\r?\n/).slice(1);
for(const line of lines){
 let [w,par,r,m,mode,...p]=line.split(',');
 let q=context.model(+m,+w,Number(par==='True'),+r).q;
 assert(q.every((x,i)=>Math.abs(x-Number(p[i]))<1e-12));
}
for (const [id,mode] of [['few',2],['medium',3],['many',4]]){
 items[id].onclick();assert(items.mode.innerHTML.includes('<strong>'+mode+'</strong>'));
}
console.log(lines.length,'scenarios and all three presets passed.');
