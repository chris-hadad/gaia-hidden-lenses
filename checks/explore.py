"""Write the standalone data explorer. No network or optional packages."""

import json
from pathlib import Path
import sys
from replay import read_table

PAGE = r"""<!doctype html>
<html lang="en">
<meta charset="utf-8">
<meta name="viewport" content="width=device-width,initial-scale=1">
<title>Two stars in a Gaia scan</title>
<style>
:root{color-scheme:light;--ink:#182e3a;--muted:#465e65;--accent:#006d56;--line:#d2ded9;--paper:#f7f8f4;--signal:#9c4216}
*{box-sizing:border-box}body{margin:0;font:17px/1.55 -apple-system,BlinkMacSystemFont,"Segoe UI",sans-serif;color:var(--ink);background:var(--paper)}
main{width:min(1100px,94%);margin:auto;padding:34px 0 50px}header{border-top:5px solid var(--accent);padding:22px 0 8px}
h1,h2,p{margin:0 0 14px}h1,h2{font-family:Georgia,serif;font-weight:500;letter-spacing:-.025em;line-height:1.14}
h1{font-size:clamp(34px,5.2vw,61px)}h2{font-size:clamp(25px,3vw,35px)}
header p,footer p{max-width:790px}p{color:var(--muted)}
.kicker{letter-spacing:.12em;text-transform:uppercase;font-size:12px;font-weight:750;color:var(--accent)}
.row{display:flex;flex-wrap:wrap;gap:10px;align-items:center}
button,select{font:inherit;color:var(--ink);background:white;border:1px solid #97ada7;padding:8px 12px;border-radius:6px;cursor:pointer}
button[aria-pressed=true]{background:var(--ink);color:white;border-color:var(--ink)}:focus-visible{outline:3px solid #1778b4;outline-offset:3px}
.card{background:white;border:1px solid var(--line);padding:clamp(15px,3vw,30px);border-radius:14px;margin:20px 0}
.grid{display:grid;grid-template-columns:1fr 1fr;gap:26px;align-items:center}
.grid>*{min-width:0}#chart{margin-top:16px}
svg{width:100%;height:auto;display:block}svg text{fill:var(--ink);font-family:inherit}
label,.angle{font-weight:600;font-size:15px}input{width:100%;accent-color:var(--accent)}
.reading{font-size:26px;letter-spacing:-.02em;font-weight:650;font-variant-numeric:tabular-nums}
small,footer{font-size:14px;color:var(--muted)}.legend{margin:4px 0 10px;font-size:14px}
.green{color:var(--accent)}.rust{color:var(--signal)}
table{font-size:15px;font-variant-numeric:tabular-nums;border-collapse:collapse;width:100%;min-width:650px}
th,td{text-align:right;border-bottom:1px solid var(--line);padding:8px 10px;white-space:nowrap}
th{position:sticky;top:0;background:#ecf2ee}th:first-child,td:first-child{text-align:left}
.scroller{overflow:auto;max-height:325px;border:1px solid var(--line);margin:16px 0}
footer{padding:6px 3px}
@media(max-width:720px){.grid{grid-template-columns:1fr;gap:10px}main{padding-top:18px}body{font-size:16px}.card{margin-top:14px}}
nav{display:flex;flex-wrap:wrap;align-items:center;gap:0 .9rem;margin-bottom:.8rem;font-size:.875rem}
nav a{padding:.3rem 0}
a{color:var(--accent);text-underline-offset:.18em}
a:focus-visible{outline:3px solid currentColor;outline-offset:3px}
</style>
<main>
<nav aria-label="Research guides on GitHub">
 <span>GitHub</span>
 <a href="https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/README.md">Gaia guide</a>
 <a href="https://github.com/chris-hadad/gaia-hidden-lenses/blob/cosmology/README.md">Switch to cosmology</a>
</nav>
<header><p class="kicker">Gaia DR4 &nbsp; / &nbsp; 15 December 2026</p>
<h1>Two stars in a Gaia scan</h1>
<p>When Gaia measures along one direction, two stars can project onto almost the same spot. Rotate that direction to see the effect, then compare it with the released measurements.</p></header>
<div class="row"><button id="a" aria-pressed="true">#0834</button><button id="b" aria-pressed="false">#0996</button><span id="separation"></span></div>
<section class="card grid">
<div>
<svg viewBox="0 0 440 330" role="img" aria-label="An illustration of two stars and their perpendicular projections onto the chosen scan direction">
<circle cx="220" cy="158" r="135" fill="#f6f8f5" stroke="#d8e3df"/>
<path d="M220 23V293M85 158H355" stroke="#d8e3df" stroke-dasharray="3 5"/>
<g id="stars"></g><text x="220" y="321" font-size="13" text-anchor="middle">Arrow shows positive scan direction</text></svg>
</div><div>
<h2>Rotate the scan</h2>
<p>The stars stay fixed in this illustration. The dashed lines project their positions onto the scan axis.</p>
<div class="angle"><label for="angle">Angle from the pair’s perpendicular</label> · <output id="deg" for="angle"></output></div>
<input id="angle" type="range" min="-90" max="90" step=".25" value="5">
<div class="reading" id="offset"></div>
<p id="explain" aria-live="polite"></p>
<small>This idealized view fixes the pair separation at its catalogue value. The observations below also account for motion and parallax.</small>
</div></section>
<section class="card"><h2 id="title">The measured visits</h2>
<p>The orange segment gives the expected offset for a fully blended pair. Select all angles to see where that approximation breaks down. A milliarcsecond (mas) is one thousandth of an arcsecond.</p>
<div class="row"><label for="region">Separation</label><select id="region"><option value="near">Close · up to 95 mas</option><option value="all">All angles</option></select>
<label for="period">Time</label><select id="period"><option value="late">After three crossing times</option><option value="all">All periods</option></select></div>
<div class="grid"><div>
<svg id="chart" viewBox="0 0 510 363" role="img" aria-label="Along-scan residual versus projected separation in milliarcseconds"></svg>
<p class="legend"><span class="green">● Later visit</span> &nbsp; ○ Earlier visit &nbsp; <span class="rust">━ Full overlap</span></p>
</div><div><p class="kicker">Observed positions</p><div id="stats" aria-live="polite"></div><p id="note"></p>
<small>All 11 later close measurements were flagged as blended. Neither these measurements nor the underlying catalogue positions give independent confirmation of a lens.</small>
</div></div>
<div tabindex="0" role="region" aria-label="Derived measurements, horizontally scrollable" class="scroller">
<table><thead><tr><th>Day</th><th>Group</th><th>Separation</th><th>Prediction</th><th>Offset</th><th>G flux</th><th>AF</th><th>SM</th></tr></thead><tbody id="visits"></tbody></table></div>
<small>Day = BJD(TCB) − 2455197.5. Signed positions are in mas. Predictions are shown only for close angles. G flux, astrometric-field charge (AF) and Sky Mapper charge (SM) are ratios to separate baselines. A dash marks a missing measurement. The charge ratios are uncalibrated.</small>
</section>
<footer><p>These are two previously flagged cases. The original test required G-band repeats in both cases. It failed because all six later close visits to #0996 lack matching G measurements. The position-only follow-up was added after seeing this gap.</p>
<p>Chris Hadad directed this AI-assisted study. Derived from ESA/Gaia/DPAC, Gaia DR4, under <a href="https://creativecommons.org/licenses/by-nc/3.0/igo/">CC BY-NC 3.0 IGO</a>. <a href="https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/METHODS.md">Methods</a> · <a href="https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/REFERENCES.md">Credits</a> · <a href="https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/PROVENANCE.md">Limitations</a> · <a href="https://github.com/chris-hadad/gaia-hidden-lenses/blob/main/checks/README.md">Code</a>.</p></footer>
</main>
<script>
const data=__DATA__, el=id=>document.getElementById(id);
let key='0834';
const num=(x,n=2)=>x==null?'—':x.toFixed(n).replace('-','−');
function line(x,y,X,Y,color,extra=''){return '<line x1="'+x+'" y1="'+y+'" x2="'+X+'" y2="'+Y+'" stroke="'+color+'" '+extra+'/>'}
function text(x,y,label,extra=''){return '<text font-size="15" x="'+x+'" y="'+y+'" text-anchor="middle" '+extra+'>'+label+'</text>'}
function draw(){
 let angle=+el('angle').value, r=angle*Math.PI/180, u=Math.sin(r), v=-Math.cos(r);
 let a=key==='0834'?611.5:397.4, q=10**(-.4*(key==='0834'?.2:.12)), d=a*u;
 el('separation').textContent='Catalogue separation ≈ '+Math.round(a)+' mas';
 el('deg').textContent=num(angle)+'°';
 el('angle').setAttribute('aria-valuetext',num(angle)+' degrees');
 el('offset').textContent=num(d,1)+' mas projected';
 el('explain').textContent=Math.abs(d)<=95?'If the light merges, the position moves by about '+num(d*q/(1+q),1)+' mas along the scan.':Math.abs(d)<300?'Intermediate separation. A single blended position is unreliable here.':'These stars project far apart. We use later visits like these to fit the reference motion.';
 let out=line(220-149*u,158-149*v,220+149*u,158+149*v,'#182e3a','stroke-width="2"');
 out+='<path fill="#182e3a" d="M'+(220+155*u)+' '+(158+155*v)+'l'+(-13*u+5*v)+' '+(-13*v-5*u)+'l'+(-10*v)+' '+(10*u)+'Z"/>';
 for(let sign of [-1,1]){
  let dx=sign*110,x=220+dx,y=158,p=220+dx*u*u,h=158+dx*u*v,c=sign<0?'#006d56':'#ad4c07';
  out+=line(x,y,p,h,c,'stroke-dasharray="5 4" stroke-width="2"')+'<circle cx="'+x+'" cy="'+y+'" r="'+(sign<0?10:9)+'" fill="'+c+'"/><circle cx="'+p+'" cy="'+h+'" r="5" fill="white" stroke="'+c+'" stroke-width="2"/>'+text(x,137,sign<0?'Target':'Neighbour');
 }
 el('stars').innerHTML=out;
}
function plot(){
 let near=el('region').value==='near',late=el('period').value==='late';
 let rows=data.filter(a=>a.event===key&&(!near||Math.abs(a.separation)<=95)&&(!late||a.phase==='late'));
 let pts=rows.filter(a=>a.residual!=null), m=near?100:650, n=near?50:150;
 let X=x=>270+215*x/m,Y=y=>157-132*y/n,q=10**(-.4*(key==='0834'?.2:.12));
 let s='';
 for(let x of (near?[-90,-45,0,45,90]:[-600,-300,0,300,600])){
  s+=line(X(x),25,X(x),289,x===0?'#95a8aa':'#e1e8e4')+text(X(x),312,x);
 }
 for(let y of (near?[-40,-20,0,20,40]:[-120,-60,0,60,120])){
  s+=line(55,Y(y),485,Y(y),y===0?'#95a8aa':'#e1e8e4')+text(28,Y(y)+5,y);
 }
 s+=text(270,347,'Projected separation (mas)')+text(270,15,'Measured offset (mas)');
 s+=line(X(-95),Y(-95*q/(1+q)),X(95),Y(95*q/(1+q)),'#ad4c07','stroke-width="2.5"');
 for(let a of pts){
  s+='<circle cx="'+X(a.separation)+'" cy="'+Y(a.residual)+'" r="4.8" fill="'+(a.phase==='late'?'#006d56':'white')+'" stroke="'+(a.phase==='late'?'white':'#182e3a')+'" stroke-width="1.25" opacity=".85"><title>Day '+num(a.day)+', offset '+num(a.residual)+' mas</title></circle>';
 }
 el('chart').innerHTML=s;
 el('title').textContent='Measured visits to #'+key;
 let correct=pts.filter(a=>a.prediction*a.residual>0).length;
 let errors=pts.map(a=>Math.abs(a.prediction-a.residual)).sort((a,b)=>a-b);
 let mid=(errors[Math.floor((errors.length-1)/2)]+errors[Math.floor(errors.length/2)])/2;
 el('stats').innerHTML='<div class="reading">'+pts.length+' measured offsets</div><p>'+new Set(pts.map(a=>a.group)).size+' scan groups · '+rows.filter(a=>a.g_ratio!=null).length+' G measurements</p>';
 el('note').textContent=near?'The predicted sign agrees in '+correct+' of '+pts.length+' visits. The median absolute error is '+num(mid)+' mas.':'The simple prediction applies only to the short orange segment. The large offsets outside it are failures of a simple two-regime account.';
 el('visits').innerHTML=rows.map(a=>'<tr>'+[num(a.day),a.group,num(a.separation),Math.abs(a.separation)<=95?num(a.prediction):'—',num(a.residual),num(a.g_ratio),num(a.af_ratio),num(a.sm_ratio)].map(x=>'<td>'+x+'</td>').join('')+'</tr>').join('');
}
function choose(k){
 key=k; el('a').setAttribute('aria-pressed',k==='0834');el('b').setAttribute('aria-pressed',k==='0996');draw();plot();
}
el('a').onclick=()=>choose('0834');el('b').onclick=()=>choose('0996');
el('angle').oninput=draw; el('region').onchange=plot; el('period').onchange=plot; choose(key);
</script>
</html>
"""


if __name__ == "__main__":
    data = json.dumps(read_table(), separators=(",", ":"), allow_nan=False)
    file = Path(sys.argv[1] if len(sys.argv) > 1 else "explore.html")
    file.write_text(PAGE.replace("__DATA__", data), encoding="utf-8")
