const fs=require('fs'),vm=require('vm'),assert=require('assert')
const src=fs.readFileSync(__dirname+'/quantum-lab.html','utf8').split('<script>')[1].split('</script>')[0]
const dom={slider:{value:775},flux:{value:'inclusive'},sign:{value:'+'},rank:{value:1},phase:{value:'plus'}}
const ctx={document:{getElementById:id=>dom[id]??={}}};vm.runInNewContext(src,ctx)
let n=0
for(const row of vm.runInNewContext('S',ctx)){
 dom.slider.value=Math.round(row.cosmological_constant*1000);dom.flux.value=row.flux_rule;dom.sign.value=row.sign;ctx.draw()
 assert(dom.result.innerHTML.includes(row.outcome+' growing dimensions'));n++
}
for(let k=1;k<=118;k++)for(let p of ['plus','minus','none']){
 dom.rank.value=k;dom.phase.value=p;ctx.draw();assert(!/NaN|undefined|Infinity/.test(dom.detail.innerHTML));n++
}
console.log(n,'views checked')
