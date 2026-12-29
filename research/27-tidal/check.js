const vm=require('vm'),fs=require('fs'),assert=require('assert');
const html=fs.readFileSync('tidal-lab.html','utf8');
const e=Object.fromEntries([...html.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{}]));
e.span.value=1;e.noise.value=.01;
const c=vm.createContext({document:{getElementById:k=>e[k]}});
vm.runInContext(html.split('<script>')[1].split('</script>')[0]+';globalThis.data=rows;',c);
e.long.onclick();assert.equal(e.keep.textContent,'0.610%');
e.peak.onclick();assert.equal(e.g.textContent,'4.6019');
e.zero.onclick();assert.equal(e.g.textContent,'0');
e.span.value=2;e.span.oninput();assert.equal(e.g.textContent,'3.7236');
e.size.value=0;e.size.oninput();assert.equal(e.g.textContent,'0');
const db=new Map(c.data.map(r=>[r[0],r]));
const input=fs.readFileSync('response.csv','utf8').trim().split(/\r?\n/).slice(1);
for(const row of input){
 const [y,a,g,w]=row.split(',').map(Number);
 assert.equal(db.get(y)[[1,1.5,2,4].indexOf(a)+1],g);
 assert(Math.abs(g/Math.hypot(g,.01)-w)<1e-13);
}
console.log('PASS. Mock document. All presets, zero wavenumber, expansion,',input.length,'table values and normalized correlations.');
