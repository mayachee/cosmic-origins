const fs=require('fs'),vm=require('vm'),assert=require('assert');
const page=fs.readFileSync(__dirname+'/expansion-lab.html','utf8');
let items=Object.fromEntries(Array.from(page.matchAll(/id="(.*?)"/g),m=>[m[1],{value:0}]));
const ctx={document:{getElementById:k=>items[k]}};
vm.runInNewContext(page.match(/<script>([\s\S]*?)<\/script>/)[1],ctx);
for(let i=0;i<15;i++){
 items.choice.value=i;ctx.draw();
 assert(!items.bars.innerHTML.includes('NaN'));
 assert(items.bars.innerHTML.match(/class="row"/g).length===10);
 if(i===5)assert(items.summary.innerHTML.includes("27.5%"));
}
for(let j=0;j<=1000;j++){
 items.time.value=j/10;ctx.track();
 assert(!items.radii.innerHTML.includes('NaN'));
 assert(items.radii.innerHTML.match(/class="row"/g).length===9);
}
assert(items.story.textContent.includes('3 of 9'));
console.log('15 scenarios and 1001 model clock settings passed.');
