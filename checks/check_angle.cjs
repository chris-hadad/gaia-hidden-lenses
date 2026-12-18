// Verify every interval against a separate quadrature and check the visible labels and plot positions.
const fs = require("node:fs");
const assert = require("node:assert/strict");
const path = require("node:path");
const vm = require("node:vm");
const { execFileSync } = require("node:child_process");
const source = fs.readFileSync(path.join(__dirname,"..","angle.html"),"utf8");
const script = source.split("<script>")[1].split("</script>")[0];
const python = execFileSync("python3",["-B","-W","error",path.join(__dirname,"angle","example.py"),"--values"],{encoding:"utf8",maxBuffer:4<<20});
const records = JSON.parse(python);
const nodes = {};
function make(id){
  return { id, value:"60", textContent:"",dataset:{},style:{},children:[],attrs:{},
    setAttribute(k,v){this.attrs[k]=v;}, addEventListener(k,v){this[k]=v;},
    append(...values){this.children.push(...values);},replaceChildren(){this.children=[];},
    querySelectorAll(type){assert.equal(type,"button");return this.children;}
  };
}
for(const id of ["ruler","errors","pair","power","speed","speedValue","verdict","overlap","ranges","changed"])nodes[id]=make(id);
for(const [id,values] of Object.entries({ruler:["scaled","integrated"],errors:["release","paper"],pair:["0","1"]})){
  for(const v of values){
    const b=make(v);b.dataset.id=v;nodes[id].append(b);
    assert.ok(source.includes('data-id="'+v+'"'));
  }
}
const context = vm.createContext({document:{createElement:make,getElementById:id=>nodes[id]}});
vm.runInContext(script+"\nglobalThis.data=example;",context,{timeout:2000});
function choose(id,value){
  const buttons=nodes[id].children;
  buttons.find(b=>b.dataset.id===String(value)).click();
  assert.deepEqual(buttons.filter(b=>b.attrs["aria-pressed"]==="true").map(b=>b.dataset.id),[String(value)]);
}
let maxError=0, matches=0, endpoints=0;
const seen=new Set();
function checkBand(row,lo,hi,min,max){
  const bar=row.children[1].children.at(-1);
  const s=parseFloat(bar.style.left),w=parseFloat(bar.style.width);
  assert.ok(s>=0&&s+w<=100&&w>0);
  const err=Math.max(Math.abs((max-min)*s/100+min-lo),Math.abs((max-min)*(s+w)/100+min-hi));
  maxError=Math.max(maxError,err);
  assert.ok(err<1e-6,"bar endpoints differ from independent integration");
  endpoints+=2;
}
let prior="";
for(const [key,i,n,rows] of records){
  if(prior!==key+i){
    const [law,errors]=key.split("-");
    choose("ruler",law);choose("errors",errors);choose("pair",i);
    const [a,b,c,d]=context.data.models[key].power;
    const fmt=x=>x.toFixed(x===80.007?3:2);
    [a,a,b,c,d].forEach(([lo,hi],j)=>{
      const row=nodes.power.children[j];
      checkBand(row,lo,hi,79,82.25);
      assert.equal(row.children[2].textContent,fmt(lo)+"–"+fmt(hi)+"%");
      assert.equal(row.children[2].className,lo>=80?"green":"orange");
    });
    prior=key+i;
  }
  nodes.speed.value=String(n);nodes.speed.input();
  assert.equal(nodes.speedValue.textContent,(n/20).toFixed(2));
  assert.equal(nodes.speed.attrs["aria-valuetext"],nodes.speedValue.textContent);
  const lo=Math.max(...rows.map(r=>r[0])),hi=Math.min(...rows.map(r=>r[1]));
  assert.equal(nodes.overlap.textContent.startsWith("All three"),lo<=hi);
  const dx=Math.abs(hi-lo);
  assert.ok(nodes.overlap.textContent.includes(dx<.005?"under 0.005":dx.toFixed(2)));
  matches+=Number(lo<=hi);
  for(const [j,[left,right]] of rows.entries()){
    const row=nodes.ranges.children[j];
    checkBand(row,left,right,-10,35);
    assert.equal(row.children[2].textContent,left.toFixed(2)+" to "+right.toFixed(2));
    const bars=row.children[1].children;
    assert.equal(bars.length,lo<hi?2:1);
    if(lo<hi){
      assert.ok(Math.abs(parseFloat(bars[0].style.left)*.45-10-lo)<1e-6);
      assert.ok(Math.abs(parseFloat(bars[0].style.width)*.45-(hi-lo))<1e-6);
    }
  }
  seen.add([key,i,n].join("/"));
}
assert.equal(seen.size,4*2*81);
assert.equal(records.length,seen.size);
assert.ok(matches>0&&matches<seen.size);
if(process.argv[2]){
  const detail=JSON.parse(fs.readFileSync(process.argv[2],"utf8"));
  // Recount the diagnostic batches separately from the power calculation.
  const totals={target:0,underBound:0,aboveGoal:0,underGoal:0,rival:0,overSize:0};
  const missed=[];
  for(const [name,{count,draws}] of Object.entries(detail.exercises.cases)){
    const lo=(name==="tightened"?detail.sharper:detail.lower[name]).rule.lower;
    assert.equal(draws,32768);
    assert.equal(count.length,name.endsWith("-global-last")?4:3);
    const [first,up,down,...other]=count;
    for(const n of [first,...other]){
      totals.target++;
      if(n/draws<lo)totals.underBound++;
      if(lo>.8){
        totals.aboveGoal++;
        if(n/draws<.8){totals.underGoal++;missed.push(name);}
      }
    }
    for(const n of [up,down]){
      totals.rival++;
      if(n/draws>.05)totals.overSize++;
    }
  }
  console.log("Diagnostic batches",totals,missed);
  assert.deepEqual(totals,{target:21,underBound:10,aboveGoal:16,underGoal:2,rival:34,overSize:7});
  assert.deepEqual(missed.sort(),["integrated-paper-none","tightened"]);
  const old=detail.upper.extension["scaled-release"].up;
  const updated=detail.upper.refits.refined["scaled-release-local"];
  assert.ok(old.local[0]>5.96 && old.global_outer[0]>21.14);
  assert.ok(Math.abs(updated.innovation[0]-.0603)<.00005 && updated.upper.dual<.7984);
  for(const [key,value] of Object.entries(context.data.models)){
    for(const [i,col] of ["none","local","global","global-last"].entries()){
      const name=key+"-"+col;
      const lower=name==="scaled-paper-local"?detail.sharper.rule.lower:detail.lower[name].rule.lower;
      const upper=detail.upper.refits.refined[name].upper.dual;
      const [lo,hi]=value.power[i];
      assert.ok(lo<=100*lower && lower<=upper && 100*upper<=hi);
    }
    const run=detail.upper.slope[key].bounded;
    assert.equal(run.mix,value.amount);assert.equal(run.k,value.cap);
  }
}
console.log({settings:seen.size,matches,endpoints,maxError});
