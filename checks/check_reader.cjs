// Optional Node check of the offline calculator. No browser, packages or network.
"use strict";
const assert = require("node:assert/strict");
const fs = require("node:fs");
const vm = require("node:vm");
const path = require("node:path");
const {execFileSync} = require("node:child_process");
const file = name=>path.join(__dirname,"..",name);
const html=fs.readFileSync(file("distances.html"),"utf8");
assert(!/(fetch\(|\bsrc=|XMLHttpRequest|WebSocket|<iframe|window\.|\.cookie\b)/i.test(html));
const code=html.match(/<script>([\s\S]*?)<\/script>/)[1];
function makeElement() {
  return {attrs:{},children:[],clientWidth:700,
    get valueAsNumber(){return Number(this.value);},
    addEventListener(type,fn){this[type]=fn;},setAttribute(k,v){this.attrs[k]=v;},
    append(child){this.children.push(child);}};
}
const els={};
for (const [,id] of html.matchAll(/\bid="([^"]+)"/g)) {
  assert(!els[id]);
  els[id]=makeElement();
}
els.mode.value="exact";
els.extent.value="600";
els.redshift.value="295";
const env={document:{getElementById:k=>els[k],createElement:makeElement},
  ResizeObserver:class{observe(){}}};
vm.runInNewContext(code.replace("const percent=x=>", "globalThis.read=measure; const percent=x=>"),env,{timeout:10000});
const refs=JSON.parse(execFileSync(process.env.PYTHON || "python3",["-BS",file("checks/independent.py")]));
assert.equal(els.redshift.attrs["aria-valuetext"],"0.295");
assert.equal(refs.pairs.length,7);
assert.equal(els.jump.children.length,7);
let largest=0;
for (const [i,r] of refs.pairs.entries()) {
  els.jump.children[i].click();
  assert.equal(els.selected.textContent,r.z.toFixed(3));
  assert.equal(els.redshift.attrs["aria-valuetext"],r.z.toFixed(3));
  const values=env.read(r.z,"exact");
  for (const [j,coord] of ["radial","transverse","volume"].entries()) {
    for(let k=0;k<2;k++){
      largest=Math.max(largest,Math.abs(values[j+1][k]-r[coord][k]));
      assert(els.values.innerHTML.includes(r[coord][k].toFixed(5)));
    }
  }
  assert.equal((els.values.innerHTML.match(/class="selected"/g)||[]).length,i===0?1:2);
  assert.equal(els.jump.children[i].attrs["aria-pressed"],"true");
}
for(const r of refs.gentle){
  const values=env.read(r.z,"gentle");
  for (const [j,coord] of ["radial","transverse","volume"].entries()){
    for (let k=0;k<2;k++) largest=Math.max(largest,Math.abs(values[j+1][k]-r[coord][k]));
  }
}
assert(largest<2e-8,largest);
assert.equal(els.extent.value,"2330");
els.extent.value="600";els.extent.change();
assert.equal(els.redshift.valueAsNumber,600);
for(const w of [240,276,300,375,414,480,570,700,830,960]){
  els.density.clientWidth=els.residual.clientWidth=w;
  for(const mode of ["exact","gentle"]){
    els.mode.value=mode;els.mode.change();
    for(const span of ["600","2330"]){
      els.extent.value=span;els.extent.change();
      for(const z of [0,50,295,333,510,Number(span)]){
        els.redshift.value=String(z);els.redshift.input();
        assert.equal(els.selected.textContent,(z/1000).toFixed(3));
        assert.equal(els.redshift.attrs["aria-valuetext"],els.selected.textContent);
        for(const p of ["density","residual"]){
          const svg=els[p].innerHTML;
          assert(!/NaN|undefined|Infinity/.test(svg));
          assert.equal((svg.match(/<polyline/g)||[]).length,2);
          for(const [,points] of svg.matchAll(/points="([^"]+)"/g)){
            for(const point of points.split(" ")){
              const [x,y]=point.split(",").map(Number);
              assert(46<=x && x<=w-16 && 22<=y && y<=(p==="density"?164:151));
            }
          }
        }
      }
    }
  }
}
for(const mode of ["exact","gentle"]){
  let previous=Infinity;
  for(let i=0;i<=2330;i++){
    const values=env.read(i/1000,mode);
    assert(values[0][1]>0 && values[0][1]<=previous+1e-12);
    previous=values[0][1];
    if(mode==="exact"&&i>=510)assert(values.slice(1).every(row=>Math.abs(row[2])<1e-6));
    if(mode==="gentle"&&i===295)assert(Math.abs(values[3][2]+.034496131)<1e-6);
  }
}
console.log("Verified the seven redshifts, two models, ten widths and 4,662 curve values.");
console.log("Largest difference from independent.py in a predicted ratio",largest);
