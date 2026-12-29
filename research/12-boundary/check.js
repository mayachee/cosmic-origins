const fs=require('fs'),vm=require('vm'),assert=require('assert');
const src=fs.readFileSync(__dirname+'/boundary-lab.html','utf8').split('<script>')[1].split('</script>')[0];
const dom={time:{value:200},rule:{value:0}};
vm.runInNewContext(src,{document:{getElementById:id=>dom[id]??={}}});
let checks=0;
for(let r=0;r<=4;r++){
 dom.rule.value=r;dom.rule.onchange();
 for(let v of (r===0?[0]:r<3?[.000001,.00001,.0001,.001,.01,.1]:[.00001,.0001,.001])){
 dom.magnitude.value=v;
 for(let t=0;t<=200;t++){
  dom.time.value=t;dom.time.oninput();
  assert(!/NaN|undefined/.test(dom.bars.innerHTML+dom.detail.textContent));checks++;
 }
 }
}
console.log('Frames checked',checks);
