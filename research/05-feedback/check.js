const fs=require('fs'),vm=require('vm'),assert=require('assert');
const h=fs.readFileSync(__dirname+'/feedback-lab.html','utf8');
const els=Object.fromEntries(Array.from(h.matchAll(/id="(.*?)"/g),m=>[m[1],{value:0,style:{}}]));
els.a.value=.6;
const ctx={document:{getElementById:k=>els[k]}};
vm.runInNewContext(h.match(/<script>([\s\S]*?)<\/script>/)[1],ctx);
assert(els.early.textContent==='98.5%' && els.base.textContent==='27.5%');
for(const a of [.2,.45,.6,.8,1,1.5,2])for(let j=0;j<=4;j++){
 els.a.value=a;els.law.value=j;ctx.draw();
 assert(!JSON.stringify(els).includes('NaN'));
 if(a===.6&&j===2)assert(els.selected.textContent==='29.2%');
}
console.log('All 35 settings passed.');
