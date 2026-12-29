const vm=require('vm'),fs=require('fs'),assert=require('assert');
const html=fs.readFileSync('bounce-lab.html','utf8');
const el=Object.fromEntries([...html.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{setAttribute(n,v){this[n]=v}}]));
for(const [k,v] of Object.entries({size:4,curv:.001,q:60,transition:6}))el[k].value=v;
const ctx=vm.createContext({document:{getElementById:k=>el[k]}});
vm.runInContext(html.split('<script>')[1].split('</script>')[0],ctx);
const table=n=>fs.readFileSync(n+'.csv','utf8').trim().split(/\r?\n/).slice(1).map(r=>r.split(',').map(Number));
const bounds=table('bounds'),roots=table('solutions');
for(const [k,x,m,s] of bounds){
 const [u,v]=ctx.limits(x,k);
 assert(Math.abs(u/m-1)<1e-12&&Math.abs(v/s-1)<1e-12);
}
for(const [k,r,x] of roots)assert(Math.abs(ctx.solve(k,r)/x-1)<1e-12);
el.flat.onclick();assert.equal(el.xb.textContent,'No bounce');
el.early.onclick();assert.equal(el.size.value,6);
el.default.onclick();assert.equal(el.size.value,4);
for(let i=1;i<100;i++){const q=i/100;assert.equal(ctx.radius(0,q),1);assert.equal(ctx.radius(-1.5,q),ctx.radius(1.5,q))}
console.log('PASS simulated document, all controls tested via formulas or presets,',bounds.length,'bound pairs,',roots.length,'roots, 99 bounce shapes.');
