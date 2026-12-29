const fs=require('fs'),vm=require('vm'),assert=require('assert');
const source=fs.readFileSync(__dirname+'/quanta-lab.html','utf8').split('<script>')[1].split('</script>')[0];
const dom={time:{value:80}};
vm.runInNewContext(source,{document:{getElementById:id=>dom[id]??={}}});
assert(dom.outcome.textContent.startsWith('3 '));dom.swap.onclick();assert(dom.outcome.textContent.startsWith('5 '));
dom.rates.children=Array.from({length:4},()=>({focus:()=>{}}));
const click=i=>dom.rates.onclick({target:{closest:()=>({dataset:{i}})}});
for(let a=0;a<24;a++){
 dom.order.value=a;dom.order.onchange();
 for(let i=0;i<4;i++)for(let j=i+1;j<4;j++){
  click(i);click(j);assert(+dom.order.value!==a);click(j);click(i);assert(+dom.order.value===a);
 }
 for(let t=0;t<=200;t++){
  dom.time.value=t;dom.time.oninput();assert(!/NaN|undefined/.test(dom.bars.innerHTML))
 }
}
console.log('All 144 swaps and 4,824 recorded frames checked.')
