const fs=require('fs'),vm=require('vm'),assert=require('assert');
const src=fs.readFileSync(__dirname+'/dilaton-lab.html','utf8').split('<script>')[1].split('</script>')[0];
const dom={field:{value:'fixed'},time:{value:400},d:{value:3}};
vm.runInNewContext(src,{document:{getElementById:id=>dom[id]??={}}});
assert(dom.radii.innerHTML.includes('15,205.66'));
for(const key of ['fixed','mass_1','mass_4']){
 dom.field.value=key;
 for(let i=0;i<=400;i++){
  dom.time.value=i;dom.time.oninput();
  assert(!/NaN|undefined/.test(dom.radii.innerHTML+dom.note.innerHTML));
 }
}
for(let i=2;i<=8;i++){
 dom.d.value=i;dom.d.oninput();
 assert(dom.modes.innerHTML.includes('<b>'+(i-1)+'</b>'))
}
console.log('1203 trajectory points and all 7 dimension choices rendered.')
