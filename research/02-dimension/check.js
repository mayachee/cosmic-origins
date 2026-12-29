const fs=require('fs'),vm=require('vm'),assert=require('assert');
const html=fs.readFileSync(__dirname+'/dimension-lab.html','utf8');
const obj=Object.fromEntries(Array.from(html.matchAll(/id="(.*?)"/g),m=>[m[1],{}]));
obj.n.value=262144;obj.r.value=2;
vm.runInNewContext(html.match(/<script>([\s\S]*?)<\/script>/)[1],{document:{getElementById:id=>obj[id]}});
for(let n of [4096,46656,262144]){
 obj.n.value=n;obj.n.onchange();
 let last=[0,0,0,0];
 for(let r=0;r<=24;r++){
  obj.r.value=r;obj.r.oninput();
  const a=Array.from(obj.bars.innerHTML.matchAll(/class="num">([0-9,]+)/g),m=>Number(m[1].replaceAll(',','')));
  assert(a.length===4&&a.every((x,j)=>last[j]<=x&&x<=n));
  if(r===2)assert.deepStrictEqual(a,[17,21,25,37]);
  if(r===12)assert.deepStrictEqual(a,[117,601,n===4096?2238:2625,393]);
  last=a;
 }
}
for(let [id,r] of [['short',2],['long',12],['far',24]]){obj[id].onclick();assert(+obj.steps.textContent===r)}
console.log("75 size and distance settings plus three shortcuts passed.");
