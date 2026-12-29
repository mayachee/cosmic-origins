// Exercise the actual offline script in a mock document. No browser dependencies.
const fs=require('fs'),vm=require('vm'),assert=require('assert');
const doc=fs.readFileSync(__dirname+'/geometry-lab.html','utf8');
const elements=Object.fromEntries([...doc.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{}]));
elements.kind.value='split';elements.time.value=70;
const env=vm.createContext({document:{getElementById:id=>elements[id]}});
vm.runInContext(doc.split('<script>')[1].split('</script>')[0],env);
let count=0;
for (const [,key] of doc.matchAll(/<option value="(.*?)"/g)){
 elements.kind.value=key;elements.kind.onchange();
 for(let t=+elements.time.min;t<=+elements.time.max;t++){
  elements.time.value=t;elements.time.oninput();
  assert.strictEqual(+elements.time.value,t);
  assert(!/NaN|undefined|Infinity/.test(JSON.stringify(elements)));
  assert(elements.plot.innerHTML.includes('<path fill='));
  assert(+elements.now.textContent===t/100);
  if(t===50&&key==='memory64')assert.strictEqual(elements.exp.textContent,'2.37%');
  if(t===70&&key==='split')assert.strictEqual(elements.exp.textContent,'50.00%');
  count++;
 }
 const a=elements.plot.innerHTML;
 elements.flip.onclick();assert.strictEqual(elements.plot.innerHTML,a);
 elements.zero.onclick();assert.strictEqual(elements.exp.textContent,'50.00%');
 elements.end.onclick();assert.strictEqual(+elements.time.value,+elements.time.max);
}
assert.strictEqual(count,1431);console.log(count+' views verified in mock document.');
