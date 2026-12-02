const {test}=require('node:test');
const assert=require('node:assert/strict');
const path=require('node:path');
const R=require(process.env.RIBOCRYPT_UMAP_RESTORE_JS || path.resolve(__dirname,'../../../inst/js/umap_selection_restore.js'));

test('last selection in localStorage: save, load, forget; a blocked or full storage never throws',()=>{
  const mem={m:new Map(),setItem(k,v){this.m.set(k,String(v));},getItem(k){return this.m.has(k)?this.m.get(k):null;},removeItem(k){this.m.delete(k);}};
  assert.equal(R.key('all_samples-Homo_sapiens'),'rc.select.last::all_samples-Homo_sapiens');
  assert.equal(R.load(mem,'c1'),null);
  assert.equal(R.save(mem,'c1','{"v":1}',123),true);
  assert.equal(R.load(mem,'c1'),'{"v":1}'); assert.equal(R.load(mem,'c2'),null);          // per species
  assert.equal(R.save(mem,'c1','x'.repeat(1500001)),false); assert.equal(R.load(mem,'c1'),'{"v":1}');   // too large: the old value stays
  assert.equal(R.forget(mem,'c1'),true); assert.equal(R.load(mem,'c1'),null);
  mem.setItem(R.key('c3'),'not json'); assert.equal(R.load(mem,'c3'),null);
  mem.setItem(R.key('c4'),JSON.stringify({v:2,s:'x'})); assert.equal(R.load(mem,'c4'),null);      // unknown version
  const broken={setItem(){throw new Error('QuotaExceededError');},getItem(){throw new Error('SecurityError');},removeItem(){throw new Error('SecurityError');}};
  assert.equal(R.save(broken,'c1','{}'),false); assert.equal(R.load(broken,'c1'),null); assert.equal(R.forget(broken,'c1'),false);
  assert.equal(R.save(null,'c1','{}'),false); assert.equal(R.load(null,'c1'),null); assert.equal(R.forget(null,'c1'),false);
});
