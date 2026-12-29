// Verify the offline lab against the Python results in predictions.csv.
const fs = require('node:fs');
const vm = require('node:vm');
const assert = require('node:assert/strict');
const read = name => fs.readFileSync(__dirname + '/' + name, 'utf8');
const html = read('portal-mixing.html');
const controls = Object.fromEntries(Array.from(html.matchAll(/id="(.*?)"/g),
    m => [m[1], {value: 0, clientWidth: 620, setAttribute() {}}]));
const buttons = Array.from(html.matchAll(/data-v="(.*?)"/g), m => ({dataset: {v: m[1]}}));
const context = vm.createContext({
    document: {getElementById: key => controls[key], querySelectorAll: () => buttons},
    window: {}
});
vm.runInContext(html.split('<script>')[1].split('</script>')[0], context);
const [head, ...lines] = read('predictions.csv').trim().split(/\r?\n/);
const columns = head.split(',');
assert(lines.length > 0);
for (const line of lines) {
    const values = line.split(',').map(Number);
    const row = Object.fromEntries(columns.map((column, i) => [column, values[i]]));
    controls.g.value = row.gD;
    controls.gap.value = row.gap_GeV;
    controls.g.onchange();
    for (const [fn, ref] of [['eps', row.eps], ['cross', row.sigma_Ar_cm2]]) {
        const actual = vm.runInContext(fn + '(+$("gap").value, +$("g").value)', context);
        assert(Math.abs(actual / ref - 1) < 1e-6, fn + ' disagrees with predictions.csv');
    }
    assert(!/NaN|undefined|Infinity/.test(controls.chart.innerHTML));
}
assert.equal(buttons.length, 4);
for (const b of buttons) {
    b.onclick();
    assert.equal(controls.gap.value, b.dataset.v);
    if (Number(b.dataset.v) === 0) assert.equal(controls.mix.innerHTML, '0');
}
console.log('PASS | Portal controls and ' + lines.length + ' simulation rows.');
