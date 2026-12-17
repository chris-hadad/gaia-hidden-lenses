"use strict";
// Evaluate the offline formulas separately from the display.
const fs = require("node:fs");
const path = require("node:path");
const vm = require("node:vm");
const {execFileSync} = require("node:child_process");
const assert = require("node:assert/strict");
const root = path.join(__dirname, "..");
const page = fs.readFileSync(path.join(root, "surveys.html"), "utf8");
const model = page.match(/<script id="model">([\s\S]*?)<\/script>/)[1];
const data = vm.runInNewContext(model+"\n({limits,steps,proposals})", Object.create(null), {timeout: 3000});
const py = String.raw`
from statistics import NormalDist
from replay import illustration,proposal
import json,math
sig=NormalDist()
base=illustration()
w=proposal("polished")
w['perfect']=proposal("extremes")['perfect']['refit']
ans={}
for k,values in base.items():
    G=w[k]['G']
    slopes=sum(w[k]['joint']['weights'])
    rows=[]
    for j in range(2,21):
        alpha=j/200
        crit=sig.inv_cdf(1-alpha)
        pair=[sig.cdf(math.sqrt(G[i][i]+.00005)-crit)+.00001 for i in range(2)]
        rows.append(pair+[min(*pair,1,values[-1]+(alpha-.05)*slopes)])
    ans[k]=rows
print(json.dumps(ans))
`;
const expected=JSON.parse(execFileSync("python3",["-BS","-c",py],{cwd:path.join(__dirname,"surveys"),encoding:"utf8",timeout:15000}));
let count=0;
assert.deepEqual(Object.keys(data.proposals).sort(),Object.keys(expected).sort());
for (const [key,rows] of Object.entries(expected)) {
  for(let i=0;i<rows.length;i++){
    const answer=data.limits(key,(i+2)/200);
    for(let j=0;j<3;j++){
      assert.ok(Math.abs(answer[j]-rows[i][j])<1e-9,key+" formula");
      assert.equal(Math.ceil(10000*answer[j]),Math.ceil(10000*rows[i][j]));
      count++;
    }
  }
}
const pairs=[[70,2,4],[71,2,2],[72,2,0],[73,1,1],[75,0,2],[79,0,1],[80,0,0]];
assert.equal(JSON.stringify(data.steps), JSON.stringify(pairs));
if(process.argv.length===3){
  const full=JSON.parse(fs.readFileSync(process.argv[2],"utf8"));
  const rules=full.lower.all.rows;
  assert.ok(rules["pair-0.072"].rule.lower>.8 && rules["other-0.072"].rule.lower>.8);
  assert.ok(rules["pair-0.073"].rule.lower>.8);
  for(const [n,ok,open] of pairs){
    const key=String(n/1000);
    assert.equal(full.links[key].pairs,190);
    assert.equal(full.links[key].unknown,ok+open);
    assert.equal(full.links[key].unknown_inside,0);
    assert.equal(ok,n<=72?2:n===73?1:0);
  }
  console.log("Verified the classifications against the four-input output.");
}
console.log("Verified",count,"values, 9 designs, 19 false-alarm levels, 7 pair settings.");
