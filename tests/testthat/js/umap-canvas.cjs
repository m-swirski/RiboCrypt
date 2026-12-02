const {test}=require('node:test');
const assert=require('node:assert/strict');
const path=require('node:path');
const U=require(process.env.RIBOCRYPT_UMAP_CANVAS_JS || path.resolve(__dirname,'../../../inst/js/umap_canvas.js'));

function payload(nLevels=3) {
  const n=40, codes=[], runs=[], x=[], y=[], q=[];
  for (let i=0;i<n;i++) { codes.push(i<20?0:i<30?1:i<36?2:3); runs.push('SRR'+i); x.push(i*100); y.push((n-i)*100); q.push(i===0?255:i*6); }
  return {schema:1,collection:'c',embedding:'2d',n,dims:2,runs,origin:[-5,2],step:0.01,coords:[x,y],axis_labels:null,hover:['tissue'],
    columns:[{id:'tissue',label:'Tissue',type:'cat',levels:['kidney','liver','brain','not annotated'],missing:3,codes},
             {id:'depth',label:'Depth',type:'num',unit:'reads',scale:'log',lo:1e5,hi:1e8,min:1e4,max:1e9,q}]};
}

test('payload decoding: coordinates, run index, counts; unknown schema is refused',()=>{
  const d=U.decodePayload(payload());
  assert.equal(d.n,40); assert.ok(Math.abs(d.coords[0][3]-(-5+3))<1e-6); assert.ok(Math.abs(d.coords[1][0]-(2+40))<1e-6);
  assert.equal(d.runIndex.get('SRR7'),7); assert.deepEqual(Array.from(d.columns[0].counts),[20,10,6,4]);
  assert.throws(()=>U.decodePayload({schema:2}),/schema/);
});

test('categorical colours: palette in rank order, Other bucket beyond the limit, missing values grey and drawn first',()=>{
  const d=U.decodePayload(payload());
  const b=U.colourBuckets(d,'tissue',[]);
  assert.deepEqual(b.names,['kidney','liver','brain','not annotated']);
  assert.deepEqual(b.colors.slice(0,3),U.PALETTE.slice(0,3));
  assert.deepEqual(Array.from(b.counts),[20,10,6,4]);
  assert.deepEqual(b.order,[3,0,1,2]);                         // grey first, then large to small: rare categories on top
  assert.equal(b.sorted.length,40); assert.equal(b.bucket[b.sorted[0]],3); assert.equal(b.bucket[b.sorted[39]],2);
  const two=U.colourBuckets(d,'tissue',[],2);                  // only two colours: brain folds into Other
  assert.deepEqual(two.names,['kidney','liver','Other','not annotated']);
  assert.deepEqual(Array.from(two.counts),[20,10,6,4]);
  assert.deepEqual(two.order.slice(0,2),[3,2]);                // missing, Other, then the coloured ones
  // colours follow the category, not the selection: the same call gives the same assignment
  assert.deepEqual(U.colourBuckets(d,'tissue',[]).colors,b.colors);
});

test('numeric colours: 255 buckets light to dark, missing values first',()=>{
  const d=U.decodePayload(payload()), b=U.colourBuckets(d,'depth',[]);
  assert.equal(b.kind,'num'); assert.equal(b.colors.length,256); assert.equal(b.order[0],255); assert.equal(b.counts[255],1);
  const lut=U.sequentialLut(255), lum=c=>c.match(/\d+/g).map(Number).reduce((a,v)=>a+v,0);
  for (let i=1;i<lut.length;i++) assert.ok(lum(lut[i])<=lum(lut[i-1]),'ramp must darken monotonically');
  assert.ok(Math.abs(U.numericValue(d.columns[1],0)-1e5)<1); assert.ok(Math.abs(U.numericValue(d.columns[1],254)-1e8)<1);
  assert.equal(U.numericValue(d.columns[1],255),null);
});

test('selection groups colouring: group colours, ungrouped libraries grey',()=>{
  const d=U.decodePayload(payload());
  const b=U.colourBuckets(d,U.GROUPS_ID,[{id:'g1',name:'a',color:'#112233',idx:[0,1,2]},{id:'g2',name:'b',idx:[5]}]);
  assert.deepEqual(b.names,['No group','a','b']); assert.equal(b.colors[1],'#112233'); assert.equal(b.colors[2],U.GROUP_PALETTE[1]);
  assert.deepEqual(Array.from(b.counts),[36,3,1]); assert.equal(b.order[0],0); assert.equal(b.bucket[5],2);
  assert.deepEqual(U.colourBuckets(d,U.GROUPS_ID,[]).names,['No group']);
});

test('lasso: polygon selection with replace, add and subtract; hidden points are skipped',()=>{
  const sx=Float32Array.from([1,5,9,5]), sy=Float32Array.from([1,5,9,1]), sq=[[0,0],[6,0],[6,6],[0,6]], none=new Uint8Array(4);
  assert.equal(U.pointInPolygon(5,5,sq),true); assert.equal(U.pointInPolygon(9,9,sq),false);
  assert.deepEqual(Array.from(U.selectPolygon(sx,sy,sq,none,'replace')),[1,1,0,1]);
  assert.deepEqual(Array.from(U.selectPolygon(sx,sy,sq,Uint8Array.from([0,0,1,0]),'add')),[1,1,1,1]);
  assert.deepEqual(Array.from(U.selectPolygon(sx,sy,sq,Uint8Array.from([1,0,1,0]),'subtract')),[0,0,1,0]);
  assert.deepEqual(Array.from(U.selectPolygon(sx,sy,sq,none,'replace',Uint8Array.from([1,0,0,0]))),[0,1,0,1]);
  const tri=[[0,0],[10,0],[0,10]];
  assert.deepEqual(Array.from(U.selectPolygon(sx,sy,tri,none,'replace')),[1,0,0,1]);
});

test('ring labels keep a minimum angular gap and their order',()=>{
  const a=U.ringLabelAngles([0.0,0.01,0.02,2.0],0.3);
  assert.ok(a[1]-a[0]>=0.3-1e-6); assert.ok(a[2]-a[1]>=0.3-1e-6); assert.ok(a[0]<a[1] && a[1]<a[2] && a[2]<a[3]);
  assert.ok(Math.abs((a[0]+a[1]+a[2])/3-0.01)<0.05);          // spread around the original direction
  assert.deepEqual(U.ringLabelAngles([1],0.5),[1]); assert.deepEqual(U.ringLabelAngles([],0.5),[]);
});

test('label anchor: the densest point of a category and the share of the category around it',()=>{
  const xs=[0,0.1,0.2,0.1,10], ys=[0,0.1,0,0.2,10], d=U.densestPoint(xs,ys,0.5);
  assert.ok(d.index<4); assert.equal(d.share,0.8);
  const spread=U.densestPoint([0,10,20,30],[0,10,20,30],0.5); assert.equal(spread.share,0.25);
});

test('number formatting for legends and tooltips',()=>{
  assert.equal(U.formatNumber(12345678),'12.3 M'); assert.equal(U.formatNumber(2e9),'2 B'); assert.equal(U.formatNumber(31),'31');
  assert.equal(U.formatNumber(0.4567),'0.457'); assert.equal(U.formatNumber(54321),'54,321'); assert.equal(U.formatNumber(NaN),'');
});

test('the browser part only starts with a document, and the file has no syntax error',()=>{
  assert.equal(typeof U.instances,'object'); assert.equal(U.instance,undefined);
});
