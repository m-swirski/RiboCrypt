const {test}=require('node:test');
const assert=require('node:assert/strict');
const path=require('node:path');
const U=require(process.env.RIBOCRYPT_UMAP_CANVAS_JS || path.resolve(__dirname,'../../../inst/js/umap_canvas.js'));
const X=require(process.env.RIBOCRYPT_UMAP_EXTRA_JS || path.resolve(__dirname,'../../../inst/js/umap_colour_extra.js'));

function data(n=6) {
  const runs=[], x=[], codes=[];
  for (let i=0;i<n;i++) { runs.push('SRR'+i); x.push(i*100); codes.push(i%2); }
  return U.decodePayload({schema:1,collection:'c',embedding:'2d',n,dims:2,runs,origin:[0,0],step:0.01,coords:[x,x],axis_labels:null,hover:[],
    columns:[{id:'tissue',label:'Tissue',type:'cat',levels:['a','b'],missing:-1,codes}]});
}
const b64=a=>Buffer.from(Uint8Array.from(a)).toString('base64');

test('numeric colouring: bytes become the quantised column of the renderer; a wrong length is refused',()=>{
  const d=data(), col=X.makeColumn({id:'x:gene',label:'ALB expression',type:'num',unit:'log10(CPM + 1)',scale:'linear',lo:0,hi:5,min:0,max:5,back:'log10p1',note:'n',b64:b64([0,254,127,255,10,20])},d.n);
  assert.equal(col.q.length,6); assert.ok(col.q instanceof Uint8Array); assert.equal(col.q[3],255);
  d.columns.push(col);
  const b=U.colourBuckets(d,'x:gene',[]);
  assert.equal(b.kind,'num'); assert.equal(b.title,'ALB expression'); assert.equal(b.counts[255],1); assert.equal(b.order[0],255);   // missing: grey, drawn first
  assert.equal(b.bucket[1],254); assert.equal(b.colors[255],'#dedede');
  assert.throws(()=>X.makeColumn({id:'x:gene',type:'num',b64:b64([1,2,3])},d.n),/3 values, the UMAP 6/);
  // hover back-transform: CPM from log10(CPM + 1)
  assert.equal(X.backValue(col,0),0); assert.ok(Math.abs(X.backValue(col,254)-99999)<1e-6); assert.equal(X.backValue(col,255),null);
  assert.equal(X.backValue({back:'',lo:0,hi:1},10),null);
});

test('categorical colouring with its own colours (QC grade): levels keep their order and colour, missing stays grey',()=>{
  const d=data(), msg={id:'x:grade',label:'QC grade',type:'cat',levels:['A','B','D','not graded'],missing:3,colors:['#184f95','#6da7ec','#c8502c'],b64:b64([0,0,1,2,3,3])};
  const col=X.makeColumn(msg,d.n); d.columns.push(col);
  const b=U.colourBuckets(d,'x:grade',[]);
  assert.equal(X.applyColumnColours(b),true);
  assert.deepEqual(b.names,['A','B','D','not graded']);
  assert.deepEqual(b.colors,['#184f95','#6da7ec','#c8502c','#dedede']);
  assert.deepEqual(Array.from(b.counts),[2,1,1,2]);
  assert.equal(X.applyColumnColours(U.colourBuckets(d,'tissue',[])),false);       // payload columns keep the palette
  assert.throws(()=>X.makeColumn(Object.assign({},msg,{b64:b64([0,0,1,2,3,9])}),d.n),/Unknown category/);
});

test('axis titles: the two axes on screen, in screen order',()=>{
  const axes=[{axis:1,label:'EMT (+), ISR markers (-; weak)',tip:'t1'},{axis:2,label:'x',tip:'t2'},{axis:3,label:'y',tip:'t3'}];
  assert.deepEqual(X.axisCaption(axes,[2,0]).map(a=>a.axis),[3,1]);
  assert.match(X.axisCaption(axes,[0,1])[0].label,/weak/);
  assert.deepEqual(X.axisCaption(null,[0,1]),[]);
});

test('the sequential ramp is perceptually uniform: OKLab lightness falls in near-equal steps, one hue',()=>{
  const lin=c=>{c/=255;return c<=0.04045?c/12.92:Math.pow((c+0.055)/1.055,2.4);};
  const oklab=(r,g,b)=>{r=lin(r);g=lin(g);b=lin(b);const l=Math.cbrt(0.4122214708*r+0.5363325363*g+0.0514459929*b),m=Math.cbrt(0.2119034982*r+0.6806995451*g+0.1073969566*b),s=Math.cbrt(0.0883024619*r+0.2817188376*g+0.6299787005*b);
    return [0.2104542553*l+0.7936177850*m-0.0040720468*s,1.9779984951*l-2.4285922050*m+0.4505937099*s,0.0259040371*l+0.7827717662*m-0.8086757660*s];};
  const lut=U.sequentialLut(255).map(c=>oklab(...c.match(/\d+/g).map(Number)));
  const L=lut.map(o=>o[0]);
  for (let i=1;i<L.length;i++) assert.ok(L[i]<L[i-1]+1e-9,'lightness must fall monotonically at step '+i);   // colour-vision safe: lightness carries the value
  // 8 equal value intervals -> lightness differences within +-25 % of their mean
  const steps=[]; for (let k=0;k<8;k++) steps.push(L[Math.round(k*254/8)]-L[Math.round((k+1)*254/8)]);
  const mean=steps.reduce((a,v)=>a+v,0)/steps.length;
  steps.forEach(s=>assert.ok(Math.abs(s-mean)/mean<0.25,'uneven lightness step '+s.toFixed(3)+' vs mean '+mean.toFixed(3)));
  assert.ok(L[0]-L[254]>0.55,'usable lightness range');
  const hue=o=>Math.atan2(o[2],o[1])*180/Math.PI;
  assert.ok(Math.abs(hue(lut[20])-hue(lut[250]))<10,'one hue');
});
