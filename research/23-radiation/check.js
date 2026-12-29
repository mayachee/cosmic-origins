const vm=require('vm'),fs=require('fs'),assert=require('assert');
const doc=fs.readFileSync(__dirname+'/radiation-lab.html','utf8');
const e=Object.fromEntries([...doc.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{}]));
const keys=['mode','cap','boundary','Q','J'];
const lists=keys.map(k=>Array.from(doc.split('<select id="'+k+'">')[1].split('</select>')[0].matchAll(/<option(?: value="([^"]+)")?(?: selected)?>([^<]+)/g),m=>m[1]||m[2]));
e.beta.value='100';keys.forEach((k,i)=>e[k].value=lists[i][i===4?7:0]);
const ctx=vm.createContext({document:{getElementById:k=>e[k]}});
vm.runInContext(doc.split('<script>')[1].split('</script>')[0],ctx);
assert.strictEqual(e.total.textContent,'99.999%');assert.strictEqual(e.bath.textContent,'50.000%');
let n=0;
function visit(i){
 if(i<keys.length){for(const v of lists[i]){e[keys[i]].value=v;visit(i+1)}return}
 e.mode.onchange();assert(!/NaN|undefined/.test(e.detail.textContent));
 if(e.Q.value==='any')assert.strictEqual(e.bath.textContent,'50.000%');n++;
}
visit(0);assert.strictEqual(n,576);
const csv=fs.readFileSync(__dirname+'/smooth.csv','utf8').trim().split(/\r?\n/).slice(1);
let trials=0;
for(const row of csv){
 const [beta,w,z,acc]=row.split(',').map(Number);if(w!==1)continue;
 e.beta.value=Math.round(1000*beta);e.beta.oninput();
 assert.strictEqual(e.all.textContent,(100*acc).toFixed(3)+'%');
 assert(!/NaN|undefined/.test(e.plot.innerHTML));trials++;
}
assert.strictEqual(trials,200);for(const k of ['weak','target','reset']) e[k].onclick();
console.log('Mock document checks passed for 576 selections, 200 slider values and three buttons.');
