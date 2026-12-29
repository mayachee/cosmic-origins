const vm=require('vm'), fs=require('fs'),assert=require('assert');
const read=n=>fs.readFileSync(__dirname+'/'+n,'utf8');
const lab=read('readout-lab.html');
const elements=Object.fromEntries([...lab.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{setAttribute(k,v){this[k]=v},addEventListener(k,f){this[k]=f}}]));
const e=elements;
for(const [k,v] of Object.entries({input:'9.105070906093704e-9',length:'64',time:'10',dimension:'8',kind:'sine',phase:'0'}))e[k].value=v;
const ctx=vm.createContext({document:{getElementById:k=>e[k],querySelectorAll:()=>Object.values(e)}});
vm.runInContext(lab.split('<script>')[1].split('</script>')[0]+';globalThis.M=samples;',ctx);
const csv=fn=>read(fn).trim().split(/\r?\n/).slice(1).map(row=>row.split(','));
const scores=csv('scores.csv'),history=csv('history.csv');
let err=0;
for(const [l,t,x,d,k,a,m,b] of scores){
 const z=ctx.score(+x,+d,k,+a,ctx.M[l][Math.round(t*50)]);
 err=Math.max(err,Math.abs(z-b));
}
assert(err<1e-13);
for(const [t,...marks] of history) [2,4,8,16,32,64,128,0].forEach((l,i)=>assert(Math.abs(marks[i]-ctx.M[l][Math.round(t*50)])<1e-13));
for(const [mode,want] of [['weak','50.00000076%'],['strong','91.483%'],['erase','50.000%'],['echo','50.000%']]){
 e[mode].onclick();assert.equal(e.success.textContent,want);
}
assert.equal(e.marks.textContent,'4.335%');
e.strong.onclick();e.phase.value='180';e.phase.input();assert.equal(e.success.textContent,'8.517%');
console.log('PASS in Node mock document.',scores.length,'scores, max error',err,history.length*8,'marks, 4 presets, 180 degree offset.');
