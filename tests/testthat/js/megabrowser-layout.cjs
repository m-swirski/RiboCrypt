const assert = require('node:assert/strict');
const fs = require('node:fs');
const vm = require('node:vm');
const {test} = require('node:test');

test('Shiny updates tolerate document targets and resolve the output by name', () => {
  const handlers = {};
  let resized = 0;
  const workspace = {clientWidth:390, querySelectorAll:()=>[plot]};
  const plot = {offsetWidth:300, offsetHeight:300, _fullLayout:{margin:{l:30,r:10}},
    closest: selector => selector === '.mega-workspace' ? workspace : null};
  const document = {addEventListener:()=>{}, getElementById:id=>id==='heatmap'?plot:null};
  vm.runInNewContext(fs.readFileSync(process.env.RIBOCRYPT_MEGA_LAYOUT_JS, 'utf8'), {
    window:{addEventListener:()=>{}, Plotly:{Plots:{resize:()=>resized++}}}, document,
    jQuery:()=>({on:(name, handler)=>handlers[name]=handler}), WeakMap,
    setTimeout:callback=>callback(), requestAnimationFrame:callback=>{callback();return 1;},
    cancelAnimationFrame:()=>{}
  });
  assert.doesNotThrow(()=>handlers['shiny:value']({target:document}));
  assert.equal(resized, 0);
  handlers['shiny:value']({target:document, name:'heatmap'});
  assert.equal(resized, 1);
  handlers['shiny:value']({target:plot});
  assert.equal(resized, 2);
});

const plain = value => JSON.parse(JSON.stringify(value, (k, v) => ArrayBuffer.isView(v) ? Array.from(v) : v));   // values from the vm realm; typed rows -> arrays

function loadLayout(extra) {
  const handlers = {}, messages = {}, inputs = [], restyles = [];
  const context = Object.assign({
    window: {addEventListener:()=>{}, Plotly:{Plots:{resize:()=>{}}, relayout:()=>{}, restyle:(plot, update, idx)=>restyles.push(update)},
      Shiny:{setInputValue:(name, value)=>inputs.push([name, value]),
        addCustomMessageHandler:(name, handler)=>messages[name]=handler}},
    document:{addEventListener:()=>{}, getElementById:()=>null},
    jQuery:()=>({on:(name, handler)=>handlers[name]=handler}), WeakMap, Uint8Array, Float32Array,
    atob:s=>Buffer.from(s, 'base64').toString('binary'),
    setTimeout:callback=>{callback(); return 1;}, clearTimeout:()=>{},
    requestAnimationFrame:callback=>{callback();return 1;}, cancelAnimationFrame:()=>{}
  }, extra || {});
  vm.runInNewContext(fs.readFileSync(process.env.RIBOCRYPT_MEGA_LAYOUT_JS, 'utf8'), context);
  return {context, handlers, messages, inputs, restyles};
}

test('base64 float32 matrices decode to float32 row views; a missing cell stays NaN (plotly gap, same as null)', () => {
  const {context} = loadLayout();
  const values = Float32Array.from([0.5, NaN, 2, -1.25]);
  const b64 = Buffer.from(values.buffer).toString('base64');
  const z = context.window.rcMegaDecode(b64, 2, 2);
  assert.equal(z.length, 2);
  assert.ok(z.every(row => ArrayBuffer.isView(row) && row.length === 2));
  assert.deepEqual(Array.from(z[0]), [0.5, NaN]);
  assert.deepEqual(Array.from(z[1]), [2, -1.25]);
  const rows = context.window.rcMegaRows(Float32Array.from([1, 2, 3, 4, 5, 6]), 3, 2);
  assert.deepEqual(plain(rows), [[1, 2], [3, 4], [5, 6]]);
});

test('a y zoom on a binned heatmap asks for full rows, a full view restores the overview', () => {
  const listeners = {};
  const plot = {id:'mb-myPlotlyPlot', data:[{z:[[1]], y:[2.5], meta:{rc_mega_binned:true, rc_mega_rows:100}}],
    on:(name, fn)=>listeners[name]=fn, removeListener:()=>{}, closest:()=>null};
  const env = loadLayout();
  env.context.document.getElementById = id => id === plot.id ? plot : null;
  env.handlers['shiny:value']({target:plot});
  listeners.plotly_relayout({'xaxis.range[0]':1, 'xaxis.range[1]':5});
  assert.equal(env.inputs.length, 0);
  listeners.plotly_relayout({'yaxis.range[0]':30.2, 'yaxis.range[1]':10.4});
  assert.deepEqual(plain(env.inputs), [['mb-mb_zoom_rows', {y0:10.4, y1:30.2}]]);
  const b64 = Buffer.from(Float32Array.from([1, 2]).buffer).toString('base64');
  env.messages['rc-mega-rows']({id:plot.id, rows:2, cols:1, z:b64, y:[10, 11]});
  assert.deepEqual(plain(env.restyles[0]), {z:[[[1], [2]]], y:[[10, 11]]});
  listeners.plotly_relayout({'yaxis.range':[0.5, 100.5]});
  assert.deepEqual(plain(env.restyles[1].z), [[[1]]]);
  assert.deepEqual(plain(env.restyles[1].y), [[2.5]]);
});

test('heatmap clicks: one click sends one mb_click after the delay, a double-click sends none', () => {
  const listeners = {}, timers = [];
  const plot = {id:'mb-myPlotlyPlot', data:[{z:[[1]], meta:{}}],
    on:(name, fn)=>listeners[name]=fn, removeListener:()=>{}, closest:()=>null};
  const env = loadLayout({
    setTimeout:callback=>{ if (/bindZoom|bindClick/.test(String(callback))) callback(); else timers.push(callback); return timers.length; },
    clearTimeout:id=>{ if (id) timers[id - 1] = null; }
  });
  const flush = () => { const run = timers.splice(0); run.forEach(cb => cb && cb()); };
  env.handlers['shiny:value']({target:plot});
  assert.equal(typeof listeners.plotly_click, 'function');
  // double-click: click (detail 1), plotly_doubleclick, click (detail 2)
  listeners.plotly_click({points:[{x:3, y:7}], event:{detail:1}});
  listeners.plotly_doubleclick();
  listeners.plotly_click({points:[{x:3, y:7}], event:{detail:2}});
  flush();
  assert.equal(env.inputs.filter(i => i[0] === 'mb-mb_click').length, 0);
  // single click (after the double-click window)
  plot.rcMegaDblAt = 0;
  listeners.plotly_click({points:[{x:4, y:9}], event:{detail:1}});
  flush();
  const clicks = plain(env.inputs.filter(i => i[0] === 'mb-mb_click'));
  assert.equal(clicks.length, 1);
  assert.equal(clicks[0][1].x, 4);
  assert.equal(clicks[0][1].y, 9);
});
