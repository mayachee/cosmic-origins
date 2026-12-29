const vm=require('vm'),fs=require('fs'),assert=require('assert');
const html=fs.readFileSync('arrows-lab.html','utf8');
const el=Object.fromEntries([...html.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{style:{},setAttribute(n,v){this[n]=v}}]));
for(const [k,v] of Object.entries({size:32,prob:95,tick:32}))el[k].value=v;
const ctx=vm.createContext({document:{getElementById:k=>el[k]}});
vm.runInContext(html.split('<script>')[1].split('</script>')[0],ctx);
assert.equal(el.e.textContent,'95.0%');
assert.equal(el.selected.textContent,'92.619%');
assert.equal(ctx.hit(32,.5,29),5489/2**32);
el.flip.onclick();assert.equal(el.l.textContent,'95.0%');
el.eq.onclick();assert.equal(el.l.textContent,'50.0%');
el.prepared.onclick();assert.equal(el.e.textContent,'95.0%');
let n=0;
for(const line of fs.readFileSync('windows.csv','utf8').trim().split(/\r?\n/).slice(1)){
 const [k,p,t,...out]=line.split(',').map(Number);
 ctx.scores(t,p,k).forEach((v,i)=>assert(Math.abs(v-out[i])<1e-12));
 n++;
}
console.log('PASS in simulated document. All presets, tail probability and '+n+' numerical settings.');
