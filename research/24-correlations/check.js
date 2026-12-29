const vm=require('vm'),fs=require('fs'),assert=require('assert');
const doc=fs.readFileSync(__dirname+'/correlation-lab.html','utf8');
const e=Object.fromEntries([...doc.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{}]));
const opts=k=>[...doc.split('<select id="'+k+'">')[1].split('</select>')[0].matchAll(/value="(.*?)"/g)].map(m=>m[1]);
e.model.value='weak_waves';e.metric.value=0;e.time.value=100;
const ctx=vm.createContext({document:{getElementById:k=>e[k]}});
vm.runInContext(doc.split('<script>')[1].split('</script>')[0],ctx);
const data=vm.runInContext('data',ctx);
let n=0;
for(const k of opts('model'))for(const m of opts('metric')){
 e.model.value=k;e.metric.value=m;
 for(let j=-200;j<=200;j++){
  e.time.value=j;e.time.oninput();
  assert(!/NaN|undefined|Infinity/.test(e.plot.innerHTML));
  for(const [id,s] of [['even',1],['odd',-1],['neutral',0]]){
    const a=data[k+'/'+s];
    if(!a)assert(s===0&&k!=='binary'&&k!=='geometric');
    const y=a?a[j+200][m]:.5;
    assert(y>=0&&y<=1&&Math.abs(parseFloat(e[id].textContent)/100-y)<.0000051);
    if(a)assert(Math.abs(y-a[200-j][m])<1e-9);
  }
  n++;
 }
}
e.model.value='weak_waves';e.metric.value=1;
e.last.onclick();e.zero.onclick();assert.strictEqual(e.even.textContent,'50.000%');
e.half.onclick();e.reverse.onclick();assert.strictEqual(e.even.textContent,'78.332%');
console.log(n+' interactive states and four buttons passed in a mock document.');
