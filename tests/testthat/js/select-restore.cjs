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

test('a URL that carries a selection is recognised (query string and hash query), the same keys as on the server',()=>{
  assert.equal(R.urlHasSelection('?level=global&subset=abc',''),true);
  assert.equal(R.urlHasSelection('?subset_hash=h',''),true);
  assert.equal(R.urlHasSelection('','#Observatory?explorer_recipe=eJy'),true);
  assert.equal(R.urlHasSelection('?level=qc&run=SRR1',''),true);
  assert.equal(R.urlHasSelection('?level=select&collection=all_samples-Homo_sapiens&colour_gene=ALB','#Observatory'),false);
  assert.equal(R.urlHasSelection('',''),false); assert.equal(R.urlHasSelection(null,null),false);
  assert.deepEqual(R.URL_KEYS,(process.env.RC_RESTORE_URL_KEYS||R.URL_KEYS.join(',')).split(','));
});
