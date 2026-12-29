const vm=require('vm'),fs=require('fs'),assert=require('assert');
const html=fs.readFileSync('mass-lab.html','utf8');
const el=Object.fromEntries([...html.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{}]));
for(const [k,v] of Object.entries({ratio:0,temp:150,gstar:106.75,lam:-3.078}))el[k].value=v;
const ctx=vm.createContext({document:{getElementById:k=>el[k]}});
vm.runInContext(html.split('<script>')[1].split('</script>')[0],ctx);
const rows=f=>fs.readFileSync(f,'utf8').trim().split(/\r?\n/).slice(1).map(r=>r.split(',').map(Number));
const a=rows('portal.csv').slice(0,102);
for(const [m,l,w,...expected] of a){
 let vals=ctx.test(l);
 vals.forEach((v,i)=>assert(Math.abs(v/expected[i]-1)<1e-12))
}
for(const [T,g,m,l] of rows('freeze-in.csv')){
 el.temp.value=T;el.gstar.value=g;el.gstar.oninput();
 assert.equal(el.mf.textContent,(m*1000).toFixed(3)+' MeV');
}
el.high.onclick();assert(el.exclude.textContent.startsWith('Above'));
el.min.onclick();assert(el.exclude.textContent.startsWith('Below'));
el.old.onclick();assert.equal(el.mass.textContent,'4.870e15 GeV');
el.new.onclick();assert.equal(el.mass.textContent,'5.026 GeV');
assert.equal(el.budget.textContent,'1.430e38');
console.log('PASS. Mock document, 102 portal settings at fixed mass, 378 freeze-in settings, four presets.');
