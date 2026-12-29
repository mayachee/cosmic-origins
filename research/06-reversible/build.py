from pathlib import Path
import csv,json
root=Path(__file__).resolve().parent
def data(file):
    with (root/file).open() as f:
        return list(csv.DictReader(f))
runs=[dict(a=float(r['a']),n=int(r['n']),counts=[int(r[f'count{i}']) for i in range(10)]) for r in data('strengths.csv')]
tests=[{k:float(v) for k,v in r.items()} for r in data('interventions.csv') if float(r['step'])==.05]
assert all(sum(r['counts'])==r['n'] for r in runs)
assert all(r['eligible']==sum(r['after_'+k] for k in ['three','four','other']) for r in tests)
page="""<!doctype html><html lang="en"><meta charset="utf-8"><meta name="viewport" content="width=device-width, initial-scale=1">
<title>Cosmic Origins • Can three directions recover?</title>
<style>
*{box-sizing:border-box}body{margin:0 auto;max-width:800px;padding:clamp(16px,4vw,40px);background:#081525;color:#f0f7ff;font:16px/1.5 system-ui,sans-serif;font-variant-numeric:tabular-nums}
header{color:#6de0ce;font-weight:700;font-size:12px;letter-spacing:2px}
h1,h2{line-height:1.14;letter-spacing:-.035em;margin:.5em 0}h1{font-size:clamp(30px,5vw,45px)}h2{font-size:23px;margin-top:0}
p,details{color:#c4d3e4}section{padding:clamp(14px,3vw,25px);border:1px solid #304860;background:#102338;border-radius:18px;margin:22px 0}
label{display:flex;flex-wrap:wrap;align-items:center;justify-content:space-between;gap:10px;color:#81eada;font-weight:600;margin:20px 0}
select{color:white;background:#142d45;font:inherit;padding:.5em 1em;border:1px solid #6d8ba7;border-radius:8px}
.row{display:grid;grid-template-columns:18px 1fr 66px;gap:10px;align-items:center;font-size:14px;margin:.4em 0}.row span:last-child{text-align:right}
.track{background:#283f58;border-radius:3px;overflow:hidden;height:14px}.bar{height:100%;background:var(--c)}
.pair{display:flex;justify-content:space-between;flex-wrap:wrap;color:var(--c);margin:1.4em 0 .5em;gap:6px}b,strong{color:#fff}summary{cursor:pointer;color:#81eada}small{display:block;color:#b2c4d7;margin:.75em 0}a{color:#81eada}</style>
<header>COSMIC ORIGINS &nbsp; / &nbsp; 06</header>
<h1>Can space return to three dimensions?</h1>
<p>Imagine nine directions curled into tiny loops. Strings wrapped around a loop can hold it small. When a pair disappears, that direction is free to grow. Here the strings can also form again.</p>
<noscript>Enable JavaScript locally to explore the recorded simulations.</noscript>
<section>
<h2>1 &nbsp; Free a fourth direction</h2>
<p>Choose when to intervene. Take every run with exactly three free directions at that time and compare two possible futures. The interaction strength is fixed at 0.8.</p>
<label>Model time <select id="clock"></select></label>
<div id="test" aria-live="polite"></div>
<small>Bars span 0–100%. The model clock measures a change in a gravitational field called the shifted dilaton. Each time selects its own group of runs.</small>
</section>
<section>
<h2>2 &nbsp; Change how often strings react</h2>
<p>Do three directions emerge consistently? Each setting below shows 12,000 runs with no intervention.</p>
<label>Interaction strength <select id="strength"></select></label>
<div id="scan" aria-live="polite"></div>
<small>Each row gives a final number of free directions and its frequency. Bars span 0–100%. Teal highlights three.</small>
</section>
<details><summary>What can the experiment tell us?</summary><p>A direction can become free long before it grows large. In these equations a permanently free direction eventually grows without bound. The reactions slow down so much that only finitely many occur. This explains why a count can last even though disturbances rarely reverse.</p>
<p>These are recorded simulations of a simplified model. We chose the reaction rates and energy reservoir. They have no observational calibration. The bound counts the required transition from four to three, including paths that first go above four. It is a mathematical ceiling, not an estimate of the actual frequency.</p></details>
<p><small>Offline experiment • Nine initial winding pairs • Energy scale 0.12 • Initial reservoir 4</small></p>
<script>
const tests=__TESTS__,runs=__RUNS__;
const el=id=>document.getElementById(id),pct=x=>(100*x).toFixed(2)+'%',num=n=>n.toLocaleString('en-US');
const bar=(v,c)=>'<div class="track"><div class="bar" style="--c:'+c+';width:'+v*100+'%"></div></div>';
const teal='#68dfca', gold='#ffac74';
function renderTest(i){
 const t=tests[i], n=t.eligible;
 const pair=(s,k,c)=>'<div class="pair" style="--c:'+c+'"><span>'+s+'</span><b>'+num(k)+' / '+num(n)+' · '+pct(k/n)+'</b></div>'+bar(k/n,c);
 el('test').innerHTML='<strong>Runs ending with three free directions</strong>'+pair('Left alone',t.base_three,teal)+pair('Fourth direction freed',t.after_three,gold)+'<p>After the intervention, <b>'+num(t.after_four)+'</b> finished at four. Another '+num(t.after_other)+' finished outside three or four.</p><small>The mathematical upper bound on returning to three at or after this time is '+(Math.ceil(t.return_upper*10000)/100).toFixed(2)+'% (rounded up).</small>';
}
function renderScan(i){
 const s=runs[i], top=s.counts.indexOf(Math.max(...s.counts));
 el('scan').innerHTML='<p>Most common count &nbsp;<b>'+top+'</b><br>Exactly three &nbsp;<b>'+num(s.counts[3])+' / '+num(s.n)+'</b></p>'+s.counts.map((n,j)=>'<div class="row"><span>'+j+'</span>'+bar(n/s.n,j===3?teal:'#809fbe')+'<span>'+pct(n/s.n)+'</span></div>').join('');
}
function setup(id,labels,start,draw){
 const a=el(id);a.innerHTML=labels.map((x,i)=>'<option value="'+i+'">'+x+'</option>').join('');a.value=String(start);a.onchange=()=>draw(+a.value);draw(start)
}
setup('clock',tests.map(r=>'u = '+r.u),4,renderTest);
setup('strength',runs.map(r=>r.a),3,renderScan);
</script></html>"""
(root/'reversible-lab.html').write_text(page.replace('__TESTS__',json.dumps(tests)).replace('__RUNS__',json.dumps(runs)),encoding='utf8')
