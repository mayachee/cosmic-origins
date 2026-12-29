const fs=require('fs'),vm=require('vm'),assert=require('assert');
const src=fs.readFileSync(__dirname+'/selection-lab.html','utf8').split('<script>')[1].split('</script>')[0];
const dom={size:{value:4},which:{value:1},pattern:{value:1}};
const context={document:{getElementById:id=>dom[id]??={}}};
vm.runInNewContext(src,context);
let n=0;
for(let [k,p,i,c] of vm.runInNewContext('data',context)){
 context.example(k,p,i+1);
 assert(dom.detail.innerHTML.includes(c?c+' directions grew':'contracted rapidly'));
 assert(!/NaN|undefined|Infinity/.test(dom.plot.innerHTML+dom.detail.innerHTML));n++;
}
context.example(9,6,1);assert(dom.detail.innerHTML.includes('7 directions grew'));
context.example(1,7,1);assert(dom.detail.textContent.includes('No run here'));
console.log(n,'checks passed')
