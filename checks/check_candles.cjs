// Exercise the offline explorer without a browser or third-party modules.
"use strict";
const assert=require("node:assert/strict");
const fs=require("node:fs"), path=require("node:path"), vm=require("node:vm");
const {createHash}=require("node:crypto");
const read=p=>fs.readFileSync(path.join(__dirname,"..",p),"utf8");
const html=read("candles.html");
assert(!/(fetch\(|\bsrc=|XMLHttpRequest|WebSocket|<iframe|\.cookie\b|localStorage)/i.test(html));
const code=html.match(/<script>([\s\S]*?)<\/script>/)[1];
function node(){return {children:[],style:{},attrs:{},dataset:{},
    append(...args){this.children.push(...args);},
    setAttribute(k,v){this.attrs[k]=String(v);},addEventListener(k,v){this[k]=v;}};}
const all={};
for(const [,id] of html.matchAll(/\bid="([^"]+)"/g)){assert(!all[id]);all[id]=node();}
const env={document:{getElementById:id=>all[id],createElement:node}};
vm.runInNewContext(code+"\n globalThis.check={classify,point,z,ruled,nCk};",env,{timeout:10000});
const {classify,point,z,ruled,nCk}=env.check;
const grid=JSON.parse(read("proposals/candles/rounded.json"));
assert.deepEqual(Array.from(z),grid.knots.map(Number));
const n=all.picks.children;
assert.equal(n.length,22);
assert.equal(all.bars.children.length,22);
let smallest=Infinity;
const failures=[];
const census=Array(23).fill(0);
for(let i=1;i<=22;i++)for(let j=i+1;j<=22;j++){
  assert.equal(classify([i,j]).status,"possible");
  assert(point(i,j,false).level>0);
  for(let b=j;b<=22;b++)for(let c=b+1;c<=22;c++){
    const choice=b===j?[i,j,c]:[i,j,b,c];
    const {status,high,low,min,max}=classify(choice);
    assert([low,high,min,max].every(Number.isFinite));
    assert.equal(status==="excluded",high<low);
    smallest=Math.min(smallest,status==="excluded"?min-max:high-low);
    if(status==="excluded"){
      failures.push(choice);
      if(j===b)census[3]++;
      else for(let k=0;k<=b-j-1;k++)census[4+k]+=nCk(b-j-1,k);
    }
  }
}
assert.deepEqual(census,Array.from(ruled));
assert.equal(census.reduce((a,b)=>a+b),3866608);
assert.equal(failures.length,899);
failures.sort((a,b)=>{for(let i=0;i<Math.min(a.length,b.length);i++)if(a[i]!==b[i])return a[i]-b[i];return a.length-b.length;});
const key=failures.map(s=>s.join(",")).join("\n")+"\n";
assert.equal(createHash("sha256").update(key).digest("hex"),grid.excluded_hash);
assert(smallest>.00003);
function selection(k,state){
  assert.equal(all.total.textContent,k+" of 22 selected");
  assert.equal(all.outcome.dataset.result,state);
  assert.equal(all.ruler.hidden,k<3);
  assert.equal(n.filter(b=>b.attrs["aria-pressed"]==="true").length,k);
  assert.equal(all.bars.children.filter(b=>b.className==="col active").length,k?1:0);
  for(const id of ["summary","answer","context","howmany"]){
    assert(!/NaN|undefined|Infinity/.test(all[id].textContent));
  }
  if(k>=3)for(const id of ["first","last","span"]){
    const x=parseFloat(all[id].style.left);
    assert(x>=0 && x<=100);
  }
}
const presets=all.presets.children;
selection(3,"excluded");
for(const [i,[k,type]] of [[3,"excluded"],[3,"possible"],[4,"excluded"],[16,"possible"],[22,"excluded"],[0,"empty"]].entries()){
  presets[i].click();
  selection(k,type);
  assert.equal(presets[i].attrs["aria-pressed"],"true");
}
for(const j of [1,2,6,21]){
  presets[2].click();
  assert.equal(n[j-1].attrs["aria-pressed"],"true");
  n[j-1].click();selection(3,"possible");
}
presets[5].click();
for(let j=0;j<22;j++){
  assert(n[j].attrs["aria-label"].includes("redshift "+z[j]));
  // For consecutive selections beginning at .05, the last scale cap
  // falls from 1.23540 at length 14 to 1.21391 at length 15.
  n[j].click();selection(j+1, j>=14?"excluded":"possible");
}
console.log("All 8,855 outer-index patterns, 22 totals, six presets and knot controls checked.");
console.log("Smallest margin",smallest);
