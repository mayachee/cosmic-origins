const vm=require('vm'),fs=require('fs'),assert=require('assert');
const doc=fs.readFileSync(__dirname+'/scale-lab.html','utf8');
const e=Object.fromEntries([...doc.matchAll(/ id="(.*?)"/g)].map(m=>[m[1],{}]));
e.prior.value='states';e.boundary.value='0';e.metric.value='2';e.size.value=80;
const ctx=vm.createContext({document:{getElementById:k=>e[k]}});
vm.runInContext(doc.split('<script>')[1].split('</script>')[0],ctx);
const data=vm.runInContext('data',ctx);
let views=0,values=0;
for(const prior of ['states','cut','levels'])for(const b of ['0','1'])for(const m of [0,1,2]){
 e.prior.value=prior;e.boundary.value=b;e.metric.value=m;
 const d=data[prior+b];
 for(let i=0;i<1000;i++){
 for(let type of ['point','window']){
 const v=d[type][i][m];assert(v>=0&&v<=1);
 if(m===2)assert(v>=.5);
 if(prior==='states'&&m===2)assert(v<(type==='point'?.91:.56));
 values++;
 }
 if(i%50===0||[79,159,999].includes(i)){
 e.size.value=i+1;e.size.oninput();assert(!/undefined|NaN|Infinity/.test(e.plot.innerHTML));
 assert.strictEqual(e.window.textContent,(100*d.window[i][m]).toFixed(3)+'%');
 assert.strictEqual(e.point.textContent,(100*d.point[i][m]).toFixed(3)+'%');views++;
 }
 }}
for(const k of ['end','next','small','reset'])e[k].onclick();
assert.strictEqual(e.window.textContent,'55.869%');assert.strictEqual(e.point.textContent,'90.661%');
console.log(values+' values checked. '+views+' views and four buttons tested in a mock document.');
