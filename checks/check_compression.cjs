"use strict";
const fs = require("node:fs"), vm = require("node:vm"), path = require("node:path");
const assert = require("node:assert/strict");
const html = fs.readFileSync(path.join(__dirname,"../compression.html"), "utf8");
const input = JSON.parse(fs.readFileSync(path.join(__dirname,"../proposals/unbinned/calculator.json"),"utf8"));
const all={};
for(const [,id] of html.matchAll(/\bid="([A-Za-z]+)"/g)){
  assert(!all[id]);
  all[id]={style:{},value:id==="limit"?25:0,
     setAttribute(k,v){this[k]=v}, getAttribute(k){return this[k]},
     addEventListener(k,v){this[k]=v}};
}
vm.runInNewContext(html.split("<script>")[1].split("</script>")[0],
                   {document:{getElementById:id=>all[id]}},{timeout:1000});
assert.equal(all.fullNumber.textContent,"2.76935");
for(const side of ["down","up"]){
 all[side].click();
 assert.equal(all[side]["aria-pressed"],"true");
 const previous={};
 for(let n=0;n<=30;n++){
  all.limit.value=n;
  all.limit.input();
  assert.equal(all.amount.textContent,(n/1000).toFixed(3)+" mag");
  for(const [view,row] of Object.entries(input[side])){
   const rem=Math.max(0,Math.abs(row.shift)-n/500);
   const energy=row.base2-row.information*(row.shift**2-rem**2);
   const expected=Math.sqrt(energy);
   assert.equal(all[view+"Number"].textContent,expected.toFixed(5));
   assert(Math.abs(parseFloat(all[view].style.width)*.06-expected)<1e-12);
   if(n)assert(expected<=previous[view]+1e-10);
   previous[view]=expected;
  }
  assert(previous.full>=previous.plus && previous.plus>=previous.spline);
  assert(all.summary.textContent.includes(all.amount.textContent));
 }
}
console.log("Verified 186 displayed separations, both rivals and the full slider range.");
