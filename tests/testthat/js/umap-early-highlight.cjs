// A highlight made on the early paint (before the server's "load" message) must reach the server.
const {test}=require('node:test');
const assert=require('node:assert/strict');
const path=require('node:path');
const file=process.env.RIBOCRYPT_UMAP_CANVAS_JS || path.resolve(__dirname,'../../../inst/js/umap_canvas.js');

const payload=(runs)=>({schema:1,collection:'c',embedding:'2d',n:runs.length,dims:2,runs,origin:[0,0],step:0.01,
  coords:[runs.map((r,i)=>i),runs.map((r,i)=>i)],axis_labels:null,hover:['tissue'],
  columns:[{id:'tissue',label:'Tissue',type:'cat',levels:['kidney','breast'],missing:null,codes:runs.map((r,i)=>i%2)}]});

function node() {
  const n={style:{},dataset:{},children:[],classList:{add(){},remove(){},toggle(){}},appendChild(c){n.children.push(c);return c;},
    addEventListener(){},setAttribute(){},getContext:()=>null,clientWidth:0,clientHeight:0};
  return n;
}
function start(files) {
  const sent=[], handlers={}, rootEl=node(); rootEl.id='sel-umap_view'; rootEl.dataset={manifest:JSON.stringify({c:{url:'early.json'}}),collection:'c'};
  const stage=()=>w.stage;
  const win={matchMedia:()=>({matches:false}),addEventListener(){},location:{search:'',hash:''},
    Shiny:{setInputValue:(id,value)=>sent.push({id:id.replace('sel-umap_view_',''),value}),addCustomMessageHandler:(n,f)=>{handlers[n]=f;}}};
  const g=globalThis; g.window=win; g.Shiny=win.Shiny;
  if (typeof g.navigator==='undefined') g.navigator={userAgent:'node'};
  g.document={readyState:'loading',addEventListener(){},createElement:node,querySelectorAll:()=>[],getElementById:()=>rootEl};
  g.fetch=url=>Promise.resolve({ok:true,text:()=>Promise.resolve(JSON.stringify(files[url]))});
  delete require.cache[require.resolve(file)];
  const api=require(file);
  const w=api.instance('sel-umap_view');
  for (const f of ['draw','resize','fit','renderLegend']) w[f]=()=>{};   // no canvas here
  w.stage.clientWidth=600;
  return {w,sent,settle:()=>new Promise(r=>setTimeout(r,20)),
    breast:()=>w.selectWhere(i=>w.data.columns[0].codes[i]===1,null,'breast')};
}

test('the highlight is announced at once and sent before "ready" when the server confirms the same map', async()=>{
  const h=start({'early.json':payload(['R0','R1','R2','R3'])});
  h.w.early(); await h.settle();
  h.breast();
  assert.equal(h.w.nSelected,2);
  assert.ok(!h.sent.some(m=>m.id==='selection'),'the Run order is not confirmed yet');
  const p=h.sent.find(m=>m.id==='pending'); assert.ok(p,'the server is told that a highlight is on its way'); assert.equal(p.value.n,2);
  h.w.load({url:'early.json',key:'early.json'}); await h.settle();
  const ids=h.sent.map(m=>m.id), i=ids.indexOf('selection');
  assert.ok(i>=0,'the highlight reaches the server'); assert.ok(i<ids.indexOf('ready'),'before ready');
  assert.deepEqual(Array.from(h.sent[i].value.idx),[1,3]); assert.equal(h.sent[i].value.label,'breast');
  assert.equal(h.sent[i].value.nonce,p.value.nonce);
  h.w.load({url:'early.json',key:'early.json'}); await h.settle();
  assert.equal(h.sent.filter(m=>m.id==='selection').length,1);          // sent once
});

test('a highlight cleared again before the confirmation is not sent as a highlight', async()=>{
  const h=start({'early.json':payload(['R0','R1','R2','R3'])});
  h.w.early(); await h.settle(); h.breast(); h.w.clearSelection(true);
  h.w.load({url:'early.json',key:'early.json'}); await h.settle();
  const s=h.sent.filter(m=>m.id==='selection'); assert.equal(s.length,1); assert.equal(s[0].value.n,0);
  assert.equal(h.sent.filter(m=>m.id==='pending').at(-1).value.n,0);
});

test('another map replaces the early one: old positions are never sent, the server hears that the highlight is gone', async()=>{
  const h=start({'early.json':payload(['R0','R1','R2','R3']),'new.json':payload(['X','R0','R1','R2','R3'])});
  h.w.early(); await h.settle(); h.breast();
  h.w.load({url:'new.json',key:'new.json'}); await h.settle();
  assert.equal(h.w.data.n,5); assert.equal(h.w.nSelected,0);
  assert.ok(!h.sent.some(m=>m.id==='selection'));
  const p=h.sent.filter(m=>m.id==='pending').at(-1).value; assert.equal(p.n,0); assert.equal(p.dropped,true);
});
