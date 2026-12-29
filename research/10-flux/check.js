const fs=require('fs'),vm=require('vm'),assert=require('assert');
const source=fs.readFileSync(__dirname+'/flux-lab.html','utf8').split('<script>')[1].split('</script>')[0];
const dom={time:{value:160},sample:{value:1},lam:{value:775}};
vm.runInNewContext(source,{document:{getElementById:id=>dom[id]??={}}});
assert(dom.summary.textContent.startsWith('46 of'));assert(dom.answers.innerHTML.includes('1.4575'));
for(let i=1;i<=2;i++)for(let t=0;t<=800;t++){
 dom.sample.value=i;dom.time.value=t;dom.time.oninput();assert(!/NaN|undefined/.test(dom.bars.innerHTML));
}
for(let i=0;i<7;i++){dom.settings.value=i;dom.settings.onchange();assert(!/NaN|undefined/.test(dom.counts.innerHTML))}
for(let i=200;i<=900;i++){dom.lam.value=i;dom.lam.oninput();assert(!/NaN|undefined/.test(dom.answers.innerHTML))}
console.log('Both histories, seven settings and 701 slider positions checked.');
