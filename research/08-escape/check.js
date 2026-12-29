const fs=require('fs'),vm=require('vm'),assert=require('assert');
const source=fs.readFileSync(__dirname+'/escape-lab.html','utf8').split('<script>')[1].split('</script>')[0];
const dom={}; for(const [id,value] of Object.entries({window:0,k:0.10,g:0.4,clock:72,sample:0}))dom[id]={value};
vm.runInNewContext(source,{document:{getElementById:id=>dom[id]??={}}});
assert(dom.total.textContent.startsWith('360 /'));
for(let s of [0,1])for(let i=0;i<=192;i++){
 dom.clock.value=i;dom.sample.value=s;dom.clock.oninput();
 assert(!/NaN|undefined/.test(dom.radii.innerHTML));
}
for(let w of [0,1])for(let k of [.1,.25,.5])for(let g of [.2,.4,.6,1,1.6]){
 dom.window.value=w;dom.k.value=k;dom.g.value=g;dom.g.onchange();
 assert(!/NaN|undefined/.test(dom.counts.innerHTML));
 if(w&&k===.1)assert(dom.total.textContent.startsWith('323 /'));
}
console.log("Checked both histories, all 15 scan settings and three extended settings.")
