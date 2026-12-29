const fs=require('fs'),vm=require('vm'),assert=require('assert');
const source=fs.readFileSync(__dirname+'/collision-lab.html','utf8').split('<script>')[1].split('</script>')[0];
const dom={}; for(const [id,value] of Object.entries({rule:'mixed',gamma:.4,clock:384,sample:0}))dom[id]={value};
vm.runInNewContext(source,{document:{getElementById:id=>dom[id]??={}}});
assert(dom.score.textContent.startsWith('116 of'));
for(let s of [0,1,2])for(let i=0;i<=384;i++){
 dom.clock.value=i;dom.sample.value=s;dom.clock.oninput();
 assert(!/NaN|undefined/.test(dom.radii.innerHTML));
 if(i===384)assert(dom.states.textContent.includes([9,3,4][s]+' large radii'))
}
for(let r of ['mixed','aligned','cutoff','baseline','narrow','wide'])for(let g of [.2,.4,.6,1,1.6]){
 dom.rule.value=r;dom.gamma.value=g;dom.rule.onchange();
 assert(!/NaN|undefined/.test(dom.bars.innerHTML+dom.floor.innerHTML));
}
console.log('Checked all 22 settings and 1155 example frames.');
