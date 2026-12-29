const vm=require('vm'),fs=require('fs'),assert=require('assert');
const doc=fs.readFileSync(__dirname+'/constraint-lab.html','utf8');
const e=Object.fromEntries([...doc.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{}]));
e.gap.value=8;e.limit.value=76;e.pulse.value=100;
const ctx=vm.createContext({document:{getElementById:k=>e[k]}});
vm.runInContext(doc.split('<script>')[1].split('</script>')[0],ctx);
assert.strictEqual(e.blank.textContent,'0.69%');assert.strictEqual(e.score.textContent,'99.20%');
for(const id of ['uniform','equal','strict','reset']){
 e[id].onclick();assert.strictEqual(e.score.textContent,({uniform:'50.00%',equal:'50.00%',strict:'100.00%',reset:'99.20%'})[id]);
}
const rows=fs.readFileSync(__dirname+'/writing.csv','utf8').trim().split(/\r?\n/).slice(1);
for(const line of rows){
 const [d,j,t,acc]=line.split(',').map(Number);e.gap.value=d;e.limit.value=j;e.pulse.value=Math.round(t*100);e.pulse.oninput();
 assert(Math.abs(parseFloat(e.score.textContent)-100*acc)<.005001);
 assert(!/undefined|NaN|Infinity/.test(e.graph.innerHTML));
}
let n=0;
const data=vm.runInContext('data',ctx),rot=vm.runInContext('rotate',ctx);
for(const rows of Object.values(data))for(const p of rows){
 for(let t=-100;t<=100;t++){
 const y=rot(p,t);assert(Math.abs(y.reduce((a,b)=>a+b,0)-1)<1e-10);
 if(t===100)assert(y.every((v,i)=>Math.abs(v-p[9-i])<1e-10));
 n++}
}
console.log(n+' normalized distributions and '+rows.length+' interface comparisons with Python verified in a mock document.');
