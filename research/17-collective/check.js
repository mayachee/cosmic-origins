const fs=require('fs'),vm=require('vm'),assert=require('assert')
const src=fs.readFileSync(__dirname+'/collective-lab.html','utf8').split('<script>')[1].split('</script>')[0]
const dom={size:{value:13},rank:{value:1},coupling:{value:2},sector:{value:'branch'}}
const ctx={document:{getElementById:id=>dom[id]??={}}};vm.runInNewContext(src,ctx)
let n=0
assert(dom.moments.innerHTML.includes('8.1%'))
for(let i=0;i<14;i++)for(let k=0;k<8;k++)for(let p of ['branch','opposite','all']){
 dom.size.value=i;dom.coupling.value=k;dom.sector.value=p;ctx.draw()
 if(i===13)assert(dom.explain.innerHTML.includes('simulation</b>'))
 assert(!/undefined|NaN|Infinity/.test(JSON.stringify(dom)));n++
}
for(let i=1;i<=118;i++){ctx.choose(i);assert(dom.detail.innerHTML.includes(i===77?'Rapid':'dimensions grow'));n++}
console.log(n,'views checked')
