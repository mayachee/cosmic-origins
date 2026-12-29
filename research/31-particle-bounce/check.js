const vm=require('vm'),fs=require('fs'),assert=require('assert');
const html=fs.readFileSync('particle-lab.html','utf8');
const el=Object.fromEntries([...html.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{style:{},setAttribute(n,v){this[n]=v}}]));
el.w.value=4;el.g.value=1;
const ctx=vm.createContext({document:{getElementById:k=>el[k]}});
vm.runInContext(html.split('<script>')[1].split('</script>')[0],ctx);
const rows=fs.readFileSync('scan.csv','utf8').trim().split(/\r?\n/).slice(1).map(r=>r.split(',').map(Number));
for(const r of rows){
 el.w.value=r[1];el.g.value=r[0];el.w.oninput();
 assert(Math.abs(+el.qv.textContent-r[6])<5.01e-5);
 assert(Math.abs(+el.qd.textContent-r[7])<5.01e-5);
 assert(Math.abs(+el.ratio.textContent-2*(r[4]+r[5])/(r[2]+r[3]))<5.1e-5);
 assert(Math.abs(['pos','neg','zero'].reduce((a,k)=>a+parseFloat(el[k].style.width),0)-100)<1e-7);
}
el.fixed.onclick();assert.equal(el.qv.textContent,'0');
el.reverse.onclick();assert(+el.qv.textContent<0);
el.basic.onclick();assert.equal(el.pp.textContent,'43.0544%');
console.log('PASS in simulated document, all '+rows.length+' settings and three presets.');
