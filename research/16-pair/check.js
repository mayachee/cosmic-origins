const fs=require('fs'),vm=require('vm'),assert=require('assert')
const src=fs.readFileSync(__dirname+'/pair-lab.html','utf8').split('<script>')[1].split('</script>')[0]
const dom={rank:{value:1},sign:{value:'positive'},error:{value:0},shape:{setAttribute(k,v){this[k]=v}}}
const ctx={document:{getElementById:id=>dom[id]??={}}};vm.runInNewContext(src,ctx)
let count=0
for(const row of vm.runInNewContext('data.gravity',ctx)){
 dom.rank.value=row.rank;dom.sign.value=row.kind;ctx.draw()
 assert(dom.result.innerHTML.includes(row.outcome==='contract'?'Rapid contraction':row.outcome+' growing'))
 assert(!/undefined|NaN/.test(dom.metrics.innerHTML+dom.result.innerHTML));count++
}
for(let i=0;i<14;i++){
 dom.error.value=i;ctx.draw();assert(dom.sensitivity.innerHTML.includes(i<7?'3 growing':'Rapid contraction'));count++
}
console.log(count,'views verified')
