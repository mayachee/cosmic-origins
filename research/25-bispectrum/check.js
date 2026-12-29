const vm=require('vm'),fs=require('fs'),assert=require('assert');
const doc=fs.readFileSync(__dirname+'/bispectrum-lab.html','utf8');
const e=Object.fromEntries([...doc.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{}]));
for(const [k,v] of Object.entries({x:30,N:128,eps:.001,box:1,angle:0}))e[k].value=v;
const ctx=vm.createContext({document:{getElementById:k=>e[k]}});
vm.runInContext(doc.split('<script>')[1].split('</script>')[0],ctx);
const rows=fn=>fs.readFileSync(__dirname+'/'+fn,'utf8').trim().split(/\r?\n/).slice(1).map(row=>row.split(',').map(Number));
const r=rows('triangles.csv'),d=rows('detector.csv');
for(const [n,a,s,b,ov,B,h,m] of r){
 e.N.value=n;e.angle.value=a;e.eps.value=s;e.box.value=b;
 const x=e.angle.oninput();assert(Math.abs(x-m)<1e-21);
}
for(const [x,c,t,occ,par,mem,sign] of d){
 e.x.value=x*100;
 for(const erase of [false,true]){
  e.erase.checked=erase;e.x.oninput();
  assert(!/NaN|undefined|Infinity/.test(e.chart.innerHTML));
  assert(Math.abs(parseFloat(e.num.textContent)/100-mem)<.0000051);
  assert(Math.abs(parseFloat(e.field.textContent)/100-(erase?.5:sign))<.0000051);
 }
}
for(const id of ['zero','example','flip','reset','null'])e[id].onclick();
assert.strictEqual(e.sign.textContent,'0');console.log(r.length,'field settings,',2*d.length,'detector settings and five buttons checked in a mock document.');
