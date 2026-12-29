const vm=require('vm'),fs=require('fs'),assert=require('assert');
const read=f=>fs.readFileSync(__dirname+'/'+f,'utf8');
const html=read('relational-clock.html');
const obj=Object.fromEntries(Array.from(html.matchAll(/id="(.*?)"/g),m=>[m[1],{value:0,style:{}}]));
obj.size.value=8;obj.coh.value=100;
vm.runInNewContext(html.match(/<script>([\s\S]*?)<\/script>/)[1],{document:{getElementById:k=>obj[k]}});
let counts=Array.from({length:6},()=>Object.fromEntries([...'ABCDEF'].map(x=>[x,0])));
for(let i=0;i<60;i++){
 for(let d=0;d<2;d++){
  for(let j=0;j<6;j++){
   const [,letter,n]=obj.position.innerHTML.match(/<strong>(.)<\/strong>, <b>(\d)/);
   assert(+n===Math.min(j,6-j));counts[j][letter]++;
   assert(!obj.ring.innerHTML.includes('NaN'));
   obj.next.onclick();
  }
  obj.flip.onclick();
 }
 obj.order.onclick();
}
counts.forEach((row,i)=>assert.deepStrictEqual(Object.values(row),i?[0,24,24,24,24,24]:[120,0,0,0,0,0]));
for(const row of read('scaling.csv').trim().split(/\r?\n/).slice(3)){
 const fields=row.split(',');
 obj.size.value=fields[0];obj.size.oninput();
 assert(Math.abs(parseFloat(obj.fraction.textContent)-100*Number(fields[4]))<.00501);
}
for(let c=0;c<=100;c++){
 obj.coh.value=c;obj.coh.oninput();
 assert(Math.abs(parseFloat(obj.chance.textContent)-(100+5*c)/6)<.05001)
}
console.log("720 walker positions, 195 graph sizes and 101 coherence weights checked.");
