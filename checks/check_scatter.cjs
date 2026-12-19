// Match every screening display with its lower and upper calculation.
"use strict";
const fs = require("node:fs");
const assert = require("node:assert/strict");
const path = require("node:path");
const vm = require("node:vm");
const page = fs.readFileSync(path.join(__dirname,"..","scatter.html"),"utf8");
const raw = page.match(/<script type="application\/json" id="results">(.+?)<\/script>/s)[1];
const data = JSON.parse(raw);
const guide = fs.readFileSync(path.join(__dirname,"..","README.md"),"utf8");
const label = guide.match(/!\[([^\]]+)\]\(scatter\.png\)/)[1];
const chart = fs.readFileSync(path.join(__dirname,"scatter","figure.py"),"utf8");
for(const text of [label, chart, page]){
 assert(text.includes("Centered normal draws before screening"));
 assert(text.includes("2,815 retained"));
 assert(/rejection probability per (draw|attempt)/i.test(text));
}
const ctx={document:{getElementById:id=>{assert.equal(id,"results");return {textContent:raw};}}};
vm.runInNewContext(page.split("<script>")[1].split("let mode=")[0]+"\nthis.show=read;",ctx,{timeout:1500});
assert.equal(data.rank,2815);
assert.equal(data.grid.length,41);
const expected = process.argv[2] ? JSON.parse(fs.readFileSync(process.argv[2],"utf8")) : null;
const report = expected && (expected.dial || expected);
if (report) assert.equal(report.rank,data.rank);
let count=0;
for (const [i,row] of data.grid.entries()){
 assert.equal(i,row.lost);
 assert.equal(row.cases.length,4);
 assert(row.naive>=.04999999 && row.naive<=1);
 if(report){
   assert.equal(report.grid[i].lost,i);
   assert(Math.abs(report.grid[i].naive-row.naive)<1e-8);
 }
 for (const mode of [0,1]) {
   const out=ctx.show(i,mode);
   const val=p=>p>.999?">99.9%":(100*p).toFixed(1)+"%";
   const [a,b]=row.cases.slice(2*mode,2*mode+2);
   for (const [j,[lo,hi]] of [a,b].entries()){
     assert(.049<=lo && lo<=hi && hi<=1 && hi-lo<.0002);
     assert.equal(out[j?"good":"any"],val((lo+hi)/2));
     if(report){
       const orig=report.grid[i].cases[2*mode+j];
       assert(Math.abs(lo-orig[0])<1e-8 && Math.abs(hi-orig[1])<1e-8);
     }
     if (i) assert(hi<=data.grid[i-1].cases[2*mode+j][1]+.0002);
   }
   assert(a[0]<=b[1]);
   assert.equal(out.naive,val(row.naive));
   assert(!out.text.includes("overlaps"));
   assert(out.text.startsWith(a[0]>=.80?"Both":b[0]>=.80?"Only":"Neither"));
   assert.equal(out.text.includes("match exactly"),a[1]===.05);
   count++;
 }
}
assert.equal(ctx.show(20,0).good,"85.9%");
assert.equal(ctx.show(20,0).any,"60.3%");
assert.equal(ctx.show(20,1).good,"77.9%");
assert.equal(ctx.show(10,0).naive,"92.1%");
assert.equal(ctx.show(40,0).any,"5.0%");
if (expected?.stress){
 for (const [j,test] of expected.stress.selected.entries()) {
   assert.equal(test.monotone,!!(j%2));
   for (const [k,n] of [[0,20],[1,10],[4,1]]){
      const [lo,hi]=data.grid[n].cases[j],ref=test.cutpoints[k];
      assert(lo<=ref.upper && hi>=ref.lower);
      assert(lo<=ref.check[1] && hi>=ref.check[0]);
   }
 }
 assert(expected.trace.lower>157.76 && expected.trace.upper<157.81);
 assert(expected.oracle.full.caps[0]<.2361);
 assert(expected.oracle.copy.at_zero>.6855);
 assert(expected.rounded[2].lower>.8156 && expected.rounded[5].lower>.9254);
}
console.log("Checked",count,"settings and 164 pairs of bounds",report?"against the numerical grid":"");
