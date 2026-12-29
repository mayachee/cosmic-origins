const vm=require('vm'),fs=require('fs'),assert=require('assert');
const doc=fs.readFileSync(__dirname+'/arrow-lab.html','utf8');
const e=Object.fromEntries([...doc.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{}]));
e.mode.value='write';e.metric.value=0;e.dist.value=48;
vm.runInNewContext(doc.split('<script>')[1].split('</script>')[0],{document:{getElementById:k=>e[k]}});
assert.strictEqual(e.left.textContent,'99.839%');assert.strictEqual(e.right.textContent,e.left.textContent);
let count=0;
for(const [,key] of doc.matchAll(/<option value="([a-z]+)"/g)){
 e.mode.value=key;e.mode.onchange();
 for(let m=0;m<2;m++){
 e.metric.value=m;e.metric.onchange();
 for(let i=0;i<=70;i++){
 e.dist.value=i;e.dist.oninput();
 assert(!/NaN|undefined|Infinity/.test(JSON.stringify(e)));
 assert.strictEqual((e.graph.innerHTML.match(/<circle /g)||[]).length,2);
 if(!['inward','outward'].includes(key))assert.strictEqual(e.left.textContent,e.right.textContent);
 count++;
 }}}
e.mode.value='outward';e.metric.value=0;e.last.onclick();assert.strictEqual(e.gap.textContent,'12.512 pp');
e.start.onclick();assert.strictEqual(e.left.textContent,'50.000%');
e.peak.onclick();assert.strictEqual(e.now.textContent,'0.48');
assert.strictEqual(count,1704);console.log(count+' states checked in mock document.');
