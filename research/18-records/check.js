const fs=require('fs'),vm=require('vm'),assert=require('assert')
const src=fs.readFileSync(__dirname+'/records-lab.html','utf8').split('<script>')[1].split('</script>')[0]
const dom={size:{value:19},coupling:{value:1},source:{value:'field'},memory:{value:7},back:{value:4},fill:{style:{}}}
const ctx={document:{getElementById:id=>dom[id]??={}}}
vm.runInNewContext(src,ctx)
assert(dom.accuracy.innerHTML.includes('99.9356'))
let n=0
for(let i=0;i<23;i++)for(let j=0;j<2;j++)for(let s of ['field','tag']){
 ctx.preset(i,j,s);assert(!/NaN|undefined|Infinity/.test(JSON.stringify(dom)));n++
}
for(let i=0;i<12;i++){dom.memory.value=i;ctx.draw();assert(!/NaN|undefined/.test(dom.graph.innerHTML));n++}
for(let i=0;i<18;i++){ctx.setBack(i);assert(dom.gravity.innerHTML.includes('3 growing')===(i<=12));n++}
console.log(n,'display checks passed')
