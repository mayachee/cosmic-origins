const vm=require('vm'),fs=require('fs'),assert=require('assert');
const html=fs.readFileSync('hydrogen-lab.html','utf8');
const el=Object.fromEntries([...html.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{setAttribute(n,v){this[n]=v}}]));
for(const [k,v] of Object.entries({z:50,mix:0,T:10000,lag:5000}))el[k].value=v;
const ctx=vm.createContext({document:{getElementById:k=>el[k]}});
vm.runInContext(html.split('<script>')[1].split('</script>')[0],ctx);
assert.equal(el.ratio.textContent,'1.82×');
const left=el.left.textContent;
el.reverse.onclick();assert.equal(el.right.textContent,left);
el.off.onclick();assert.equal(+el.left.textContent,0);
el.reset.onclick();assert.equal(el.left.textContent,left);
let n=0;
for(const line of fs.readFileSync('alignment.csv','utf8').trim().split(/\r?\n/).slice(1)){
 const [z,m,T,h,tau,peak,p,f]=line.split(',').map(Number);
 const model=ctx.model(z,m,T),vals=model.pair(h);
 assert(Math.abs(model.tau/tau-1)<1e-12);
 assert(Math.abs(vals[0]/p-1)<1e-12&&Math.abs(vals[1]/f-1)<1e-12);
 n++;
}
console.log('PASS. Node mock document, all buttons and '+n+' numerical settings.');
