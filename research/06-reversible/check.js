const fs=require('fs'),vm=require('vm'),assert=require('assert');
const dom={clock:{},strength:{},test:{},scan:{}};
const src=fs.readFileSync(__dirname+'/reversible-lab.html','utf8').split('<script>')[1].split('</script>')[0];
vm.runInNewContext(src,{document:{getElementById:id=>dom[id]}});
assert(dom.test.innerHTML.includes('0 / 3,195') && dom.test.innerHTML.includes('0.24%'));
assert(dom.scan.innerHTML.includes('3,194 / 12,000'));
for(const [input,output,n] of [['clock','test',5],['strength','scan',9]]){
 const reports=new Set();
 for(let i=0;i<n;i++){
  dom[input].value=String(i);dom[input].onchange();
  const report=dom[output].innerHTML;
  assert(!/NaN|undefined/.test(report));
  reports.add(report)
 }
 assert.equal(reports.size,n)
}
console.log('All 14 choices passed.');
