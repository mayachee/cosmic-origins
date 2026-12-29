const fs=require('fs'),vm=require('vm'),assert=require('assert');
const src=fs.readFileSync(__dirname+'/field-lab.html','utf8').split('<script>')[1].split('</script>')[0];
const dom={mode:{value:0},t:{value:200},angle:{value:90},strength:{value:.2}};
const context={document:{getElementById:id=>dom[id]??={}}};
vm.runInNewContext(src,context);
assert.equal(dom.end.textContent,'-0.04376');
context.preset(0);assert.equal(dom.end.textContent,'+0.03541');
context.preset(-90);assert.equal(dom.end.textContent,'+0.11458');
let n=0;
for(let m=0;m<15;m++)for(const a of [-180,-90,-45,0,45,90,180])for(const r of [0,.2,.8])for(const t of [0,36,120,240]){
 dom.mode.value=m;dom.angle.value=a;dom.strength.value=r;dom.t.value=t;context.draw();
 assert(!/NaN|undefined|Infinity/.test(JSON.stringify(dom)));n++;
}
context.resetLab();assert.equal(dom.end.textContent,'-0.04376');console.log(n,'checks passed');
