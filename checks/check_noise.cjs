// Exercise every integer angle at each offered reliability, with and without the microwave angle.
"use strict";
const fs = require("node:fs");
const assert = require("node:assert/strict");
const path = require("node:path");
const vm = require("node:vm");
const root = path.join(__dirname, "..");
const src = fs.readFileSync(path.join(root,"noise.html"),"utf8");
const ctx = {};
const source = src.split("<script>")[1].split("let strength=")[0];
vm.runInNewContext(source+"\nthis.data=table;this.solve=bounds;",ctx,{timeout:2000});
const {solve,data} = ctx;
assert.deepEqual(Array.from(data,r=>r[0]),[0,1,2.5,5,10,15,20,25,40,60,80,100]);
const counts={ok:0,stop:0,open:0};
for (const level of [10,20,40,60,80,100]) {
 for (const mode of [0,1]) {
  let prior=Infinity;
  for(let angle=0;angle<=90;angle++){
   const row=solve(level,angle,mode);
   const f=level*(1+Math.cos(Math.PI*angle/90))/2;
   assert(Math.abs(f-row.effective)<1e-10);
   const pick=data.filter(v=>v[0]<=f+1e-10).at(-1);
   assert.equal(row.lower,pick[mode+1]);
   assert.equal(row.step,pick[0]);
   assert(row.lower<=prior);
   prior=row.lower;
   const room=mode ? .15 : .25;
   const threshold=100*room**2/(6.5+room**2);
   const weak=level<100 && f*100/(100-level+f)<threshold-1e-10;
   const upper=angle===90?[79.52,79.84][mode]:weak?[79.86,79.96][mode]:null;
   assert.equal(row.upper,upper);
   if(upper!==null)assert(row.lower<=upper && upper<80);
   assert.equal(row.state,upper!==null?"stop":row.lower>=80?"ok":"open");
   counts[row.state]++;
  }
 }
}
assert.equal(solve(40,0,0).lower,80.17);
assert.equal(solve(40,45,0).state,"open");
assert.equal(solve(40,45,1).state,"ok");
assert.equal(solve(40,90,1).upper,79.84);
assert.equal(Object.values(counts).reduce((a,b)=>a+b),1092);
if(process.argv[2]){
 const input=JSON.parse(fs.readFileSync(process.argv[2],"utf8"));
 for(const [j,name] of ["scaled-release-none","scaled-release-local"].entries()){
  const v=input.power[name];
  for(const row of data){
   const bound=row[0]===0?v.baseline.lower:v.calibrated[row[0]===100?"1.0":String(row[0]/100)].lower;
   assert.equal(row[1+j],Math.floor(10000*bound)/100);
  }
  assert(100*v.ceiling.dual<[79.52,79.84][j]);
  assert(100*input.tolerance[name].weak.ceiling<[79.86,79.96][j]);
  assert.equal(input.tolerance[name].weak.conditional,[.25,.15][j]);
  assert(input.tolerance[name].weak.maximum<6.5);
  assert(v.calibrated["0.4"].lower*100>=[80.17,80.52][j]);
 }
 assert(input.power.certified_rank_floor>=13);
 assert(input.obstruction.auxiliary.singletons.ranks["40"].relative_floor>=.002190);
 for(const [j,name] of ["scaled-release-none","scaled-release-local"].entries()){
  const c=input.power[name].ceiling;
  const bump=.000004*(c.weights[0]+c.weights[1]);
  assert(bump<.000012 && c.dual+bump<[.7952,.7984][j]);
 }
 assert.equal(input.prediction.n_entries,83220);
 assert.equal((input.prediction.frames[2].errors["40"].relative*100).toFixed(3),"0.237");
 assert(input.obstruction.held.c.ranks["40"].relative_floor>=.00169);
 assert.equal((100*input.power.action.fraction[1]).toFixed(2),"8.09");
 for(const s of ["certificate","independent"]){
  const a=input.minimum[s];
  assert(a.lower>=.12608&&a.upper<=.12612);
 }
 assert(input.hull.guaranteed>=.80004 && input.hull.upper.dual<=.79989);
}
console.log("Checked 1,092 dial settings",counts,process.argv[2]?"and numerical report":"");
