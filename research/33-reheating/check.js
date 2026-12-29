const vm=require('vm'),fs=require('fs'),assert=require('assert');
const html=fs.readFileSync('reheating-lab.html','utf8');
const el=Object.fromEntries([...html.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{}]));
for(const [k,v] of Object.entries({tr:60,n:46.558,mass:5.026,charge:1,candidate:1.78,mid:.17,eff:.3}))el[k].value=v;
const ctx=vm.createContext({document:{getElementById:k=>el[k]}});
vm.runInContext(html.split('<script>')[1].split('</script>')[0],ctx);
const rows=f=>fs.readFileSync(f,'utf8').trim().split(/\r?\n/).slice(1).map(r=>r.split(',').map(Number));
assert(el.decision.className==='orange'&&el.verdict.className==='');
el.light.onclick();assert(el.decision.className==='');
el.old.onclick();el.charge.value=28/79;el.charge.oninput();assert(el.decision.className==='');
el.charge.value=1;el.charge.oninput();assert(el.decision.className==='orange');
for(const [i,row] of rows('reheat.csv').entries()){
 el.tr.value=i+40;el.fit.onclick();
 assert(Math.abs(el.n.value-row[7])<.00051 && +el.n.value>=45 && +el.n.value<=55);
 assert.equal(el.eps.textContent,row[6].toExponential(3));
 assert(Math.abs(+el.nb.textContent/4.05857e83-1)<.002);
}
el.reset.onclick();assert(+el.tr.value===60);
for(const row of rows('matched.csv')){
 el.candidate.value=row[0];el.mid.value=row[1];
 for(let f of [0,.3,1]){
  el.eff.value=f;el.eff.oninput();
  assert.equal(el.verdict.className,f*row[8]>=3.2e-28?'orange':'');
  assert.equal(el.rate.textContent,row[3].toExponential(3));
  assert.equal(el.pairs.textContent,(100*row[6]).toPrecision(4)+'%');
 }
}
console.log('PASS. Node simulated controls for all 41 histories, charge switch, mass presets and 27 fits at 3 efficiencies. No browser rendering test.');
