// Check home.js without a browser: node home_js_check.cjs <inst/home dir> [out.svg]
// Pure geometry, the catalog join and a full drawTree / drawList on a minimal fake DOM.
'use strict';
const fs = require('fs'), path = require('path'), assert = require('assert');
const dir = path.resolve(process.argv[2] || __dirname);
const H = require(path.join(dir, 'home.js'));
const tree = JSON.parse(fs.readFileSync(path.join(dir, 'atlas_tree.json'), 'utf8'));

// minimal DOM
class Node {
  constructor(tag, ns) { this.tagName = tag; this.ns = ns; this.attrs = {}; this.childNodes = []; this.text = ''; this.listeners = {};
    this.style = { setProperty: (k, v) => { this.style[k] = v; } }; const cl = new Set(); this.classList = { add: c => cl.add(c), remove: c => cl.delete(c), toggle: (c, on) => on ? cl.add(c) : cl.delete(c), contains: c => cl.has(c) }; this.id = ''; }
  setAttribute(k, v) { this.attrs[k] = String(v); if (k === 'id') this.id = String(v); }
  getAttribute(k) { return k in this.attrs ? this.attrs[k] : null; }
  appendChild(c) { this.childNodes.push(c); return c; }
  append(...cs) { cs.forEach(c => this.childNodes.push(typeof c === 'string' ? Object.assign(new Node('#text'), { text: c }) : c)); }
  replaceChildren() { this.childNodes = []; }
  set textContent(t) { this.text = t; this.childNodes = []; } get textContent() { return this.text + this.childNodes.map(c => c.textContent).join(''); }
  set innerHTML(t) { this.text = t; } get innerHTML() { return this.text; }
  addEventListener(e, f) { (this.listeners[e] = this.listeners[e] || []).push(f); }
  dispatch(e, ev) { (this.listeners[e] || []).forEach(f => f(ev || { preventDefault() {}, key: '' })); }
  focus() { this.dispatch('focus'); }
  getBoundingClientRect() { return { left: 0, top: 0, width: 900, height: 900 }; }
  querySelector(sel) { return this.all().find(n => sel.startsWith('#') ? n.id === sel.slice(1) : false) || null; }
  querySelectorAll(sel) { return this.all().filter(n => n.classList.contains(sel.replace(/^\./, ''))); }
  all() { return this.childNodes.flatMap(c => [c].concat(c.all ? c.all() : [])); }
  get clientWidth() { return 900; }
  toSVG() { if (this.tagName === '#text') return esc(this.text);
    const a = Object.entries(this.attrs).map(([k, v]) => ` ${k}="${esc(v)}"`).join('');
    return `<${this.tagName}${a}>${esc(this.text)}${this.childNodes.map(c => c.toSVG()).join('')}</${this.tagName}>`; }
}
const esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/"/g, '&quot;');
global.document = { createElementNS: (ns, t) => new Node(t, ns), createElement: t => new Node(t), createTextNode: s => Object.assign(new Node('#text'), { text: s }) };
const events = [];
global.window = { Shiny: { setInputValue: (k, v, o) => events.push([k, v, o]) } };

// geometry
assert.ok(Math.abs(H.angle(-0.5, 112, 3) + Math.PI / 2) < 1e-12, 'tip 0 starts at 12 o\'clock');
H.useGeom(tree); assert.strictEqual(H.G.LAB, tree.geom.LAB);
assert.ok(H.barTop(0) === H.G.B0 && H.barTop(9) > H.barTop(0));
const paths = H.branchPaths(tree);
const all = Object.values(paths).join('');
assert.ok(!/NaN|undefined|Infinity/.test(all), 'branch paths are finite');
assert.ok(Object.keys(paths).length >= 8);

// join: columns as sent by shiny, aliases folded, extras kept, no target -> disabled
const cols = { name: ['Homo sapiens', 'Cryptococcus neoformans var. grubii', 'Sars cov2', 'Danio rerio'],
  clade: ['Mammals', 'Fungi', 'Viruses', 'Other vertebrates'], libraries: [5000, 7, 2, 0], studies: [500, 2, 1, 0],
  collection: ['all_samples-Homo_sapiens', 'all_samples-Cryptococcus_neoformans_var._grubii', null, null],
  experiment: ['all_merged-Homo_sapiens', 'x', 'all_merged-Sars_cov2', null] };
const rows = H.catalogRows(cols), j = H.joinTips(tree, rows);
const crypto = j.tips.find(t => t.species === 'Cryptococcus neoformans');
assert.strictEqual(crypto.libraries, 7); assert.strictEqual(crypto.target.name, 'Cryptococcus neoformans var. grubii');
assert.deepStrictEqual(j.extra.map(r => r.name), ['Sars cov2']);
assert.strictEqual(j.tips.find(t => t.species === 'Danio rerio').target, null);
assert.deepStrictEqual(H.selection(j.tips[0].target), { species: 'Homo sapiens', collection: 'all_samples-Homo_sapiens', experiment: 'all_merged-Homo_sapiens' });

// full drawing
const root = new Node('div'); root.setAttribute('id', 'rc-home-root');
for (const id of ['rc-home-atlas', 'rc-home-tooltip', 'rc-home-list']) { const n = new Node(id === 'rc-home-atlas' ? 'svg' : 'div'); n.setAttribute('id', id); root.appendChild(n); }
H.drawTree(root, tree, j, { libraries: 5009, species: 3, studies: 503 });
const svg = root.querySelector('#rc-home-atlas'), nodes = svg.all();
const hits = nodes.filter(n => n.attrs.class === 'rc-home-hit');
assert.strictEqual(hits.length, tree.n_tips, 'one focusable hit area per tip');
// roving tabindex (QA round 2, item 17): one Tab stop, the first species with a target; arrows skip disabled tips
assert.strictEqual(hits.filter(h => h.attrs.tabindex === '0').length, 1, 'one Tab stop for the whole tree');
assert.strictEqual(hits.findIndex(h => h.attrs.tabindex === '0'), hits.findIndex(h => h.attrs['aria-disabled'] === 'false'));
{
  const on = hits.filter(h => h.attrs['aria-disabled'] === 'false'); assert.strictEqual(on.length, 2);
  on[0].dispatch('keydown', { key: 'ArrowRight', preventDefault() {} });
  assert.strictEqual(on[1].attrs.tabindex, '0', 'arrow moves the Tab stop to the next available species');
  assert.strictEqual(hits.filter(h => h.attrs.tabindex === '0').length, 1);
  on[1].dispatch('keydown', { key: 'ArrowRight', preventDefault() {} });
  assert.strictEqual(on[0].attrs.tabindex, '0', 'arrows wrap around');
  on.forEach(h => h.dispatch('blur'));   // the fake DOM sends no blur on focus moves
}
// species without a collection (QA round 2, item 15): "no browsable collection", not "0 libraries, 0 studies"
{
  const dIdx = j.tips.findIndex(t => t.species === 'Danio rerio');
  assert.match(hits[dIdx].attrs['aria-label'], /no browsable collection/);
  assert.ok(!/0 libraries/.test(hits[dIdx].attrs['aria-label']));
  const txt = H.tipText(j.tips[dIdx], '#000');
  assert.match(txt, /no browsable collection/); assert.match(txt, /Atlas in numbers/); assert.ok(!/0 libraries · 0 studies/.test(txt));
}
assert.ok(hits.every(h => h.attrs['aria-label'] && h.attrs.role === 'button'));
assert.strictEqual(nodes.filter(n => n.tagName === 'image').length, tree.icons.length);
assert.ok(!/NaN|undefined/.test(svg.toSVG()), 'svg has no NaN / undefined');
hits[0].dispatch('keydown', { key: 'Enter', preventDefault() {} });
assert.deepStrictEqual(events.at(-1), ['home_select_species', H.selection(j.tips[0].target), { priority: 'event' }]);
const disabled = hits.find(h => h.attrs.tabindex === '-1'); const n0 = events.length; disabled.dispatch('click');
assert.strictEqual(events.length, n0, 'disabled species do not fire');
hits[0].dispatch('focus'); assert.match(root.querySelector('#rc-home-tooltip').innerHTML, /5,000 libraries · 500 studies/);
// hover / focus enlarges the species' silhouette, leaving it restores it
const icon0 = nodes.filter(n => n.tagName === 'image')[tree.icons.findIndex(ic => ic.species.includes(j.tips[0].species))];
if (icon0) { assert.ok(icon0.classList.contains('rc-home-icon-hover'), 'focused species icon enlarged');
  hits[0].dispatch('blur'); assert.ok(!icon0.classList.contains('rc-home-icon-hover'), 'icon restored on blur'); }
H.drawList(root, tree, j, rows);
const list = root.querySelector('#rc-home-list');
assert.deepStrictEqual(list.childNodes.map(s => s.childNodes[0].textContent), ['Mammals · 5,000 libraries', 'Fungi · 7 libraries', 'Viruses · 2 libraries']);
if (process.argv[3]) fs.writeFileSync(process.argv[3], svg.toSVG().replace('<svg', '<svg xmlns="http://www.w3.org/2000/svg"'));
console.log(`OK tips ${tree.n_tips} segments ${tree.segments.length} icons ${tree.icons.length} svg bytes ${svg.toSVG().length}`);
// silhouettes (precomputed layout): outside the names, inside the view, not touching each other
const lay = H.iconLayout(tree);
assert.strictEqual(lay.length, tree.icons.length);
assert.ok(lay.every(p => p.r - p.size / 2 > H.G.LAB + 20 && isFinite(p.r) && p.r + p.size / 2 <= tree.view), 'icons outside the label ring, inside the view');
const boxes = tree.icons.map((ic, k) => { const s = lay[k].size / Math.max(ic.w, ic.h), c = H.pt(lay[k].r, lay[k].a); return [c[0], c[1], ic.w * s / 2, ic.h * s / 2]; });
boxes.forEach((a, i) => boxes.slice(0, i).forEach((b, k) => assert.ok(Math.abs(a[0] - b[0]) >= a[2] + b[2] || Math.abs(a[1] - b[1]) >= a[3] + b[3], `icons ${k} and ${i} overlap`)));
// connectors as in the paper figure: every icon has a leader from past its name(s) to the icon; shared icons have an arc
{
  const leads = nodes.filter(n => n.attrs.class === 'rc-home-lead'), arcs = nodes.filter(n => n.attrs.class === 'rc-home-runarc');
  const shared = tree.icons.filter(ic => ic.species.length > 1);
  assert.strictEqual(leads.length, tree.icons.length, 'one leader per icon');
  assert.ok(shared.length >= 10 && arcs.length === shared.length, 'one arc per shared icon');
  assert.ok(tree.icons.every(ic => !!ic.arc === ic.species.length > 1));
  tree.icons.forEach((ic, k) => {
    const p = ic.leader.match(/-?\d+(\.\d+)?/g).map(Number); assert.strictEqual(p.length, 6, 'leader = 3 points');
    const r0 = Math.hypot(p[0], p[1]), r1 = Math.hypot(p[2], p[3]), r2 = Math.hypot(p[4], p[5]);
    assert.ok(r0 > H.G.LAB + 15 && r0 <= r1 + 0.2 && r1 <= r2 + 0.2, `leader ${k} runs outward from the name end`);
    assert.ok(r2 < lay[k].r && r2 > lay[k].r - lay[k].size / 2 - 12, `leader ${k} ends at its icon`);
    // first leg is radial at the middle of the run's names
    const ys = ic.species.map(sp => tree.tips.find(t => t.species === sp).y), am = H.angle((Math.min(...ys) + Math.max(...ys)) / 2, tree.span || tree.n_tips, tree.gap);
    assert.ok(Math.abs(Math.atan2(Math.sin(Math.atan2(p[1], p[0]) - am), Math.cos(Math.atan2(p[1], p[0]) - am))) < 0.01, `leader ${k} starts at its names`);
  });
  // the many Saccharomyces yeasts share one icon
  const yeast = tree.icons.find(ic => ic.species.includes('Saccharomyces cerevisiae'));
  if (yeast) assert.ok(yeast.species.length >= 5 && yeast.species.every(sp => /^(Saccharomyces|Kluyveromyces|Naumovozyma|Nakaseomyces|Candida|Komagataella)/.test(sp)), 'yeasts share one icon');
  // hover on a species thickens its connector; hover on a shared icon marks all its species and names them
  const k0 = tree.icons.findIndex(ic => ic.species.includes(j.tips[0].species)), ims = nodes.filter(n => n.tagName === 'rect' && /rc-home-iconhit/.test(n.attrs.class || ''));
  assert.strictEqual(ims.length, tree.icons.length, 'one hit box per icon');
  hits[0].dispatch('focus'); assert.ok(leads[k0].classList.contains('rc-home-lead-hover'));
  hits[0].dispatch('blur'); assert.ok(!leads[k0].classList.contains('rc-home-lead-hover'));
  const ks = tree.icons.findIndex(ic => ic.species.length > 1), labs = nodes.filter(n => /rc-home-label/.test(n.attrs.class || ''));
  ims[ks].dispatch('mousemove', { clientX: 5, clientY: 5 });
  assert.match(root.querySelector('#rc-home-tooltip').innerHTML, new RegExp(`${tree.icons[ks].species.length} species share this silhouette`));
  const marked = labs.filter(l => l.classList.contains('rc-home-hover')).length;
  assert.strictEqual(marked, tree.icons[ks].species.length, 'all species of a shared icon are marked');
  ims[ks].dispatch('mouseleave'); assert.strictEqual(labs.filter(l => l.classList.contains('rc-home-hover')).length, 0);
  // click on the icon of one available species opens it (Homo sapiens has a target in this catalog)
  const n1 = events.length; ims[k0].dispatch('click');
  assert.deepStrictEqual(events.at(-1), ['home_select_species', H.selection(j.tips[0].target), { priority: 'event' }]); assert.strictEqual(events.length, n1 + 1);
  console.log(`OK connectors: ${leads.length} leaders, ${arcs.length} arcs`);
}
// species_info hover: columns -> rows keep the info fields, a renamed species joins its tip by binomial, text is escaped
{
  const tip0 = tree.tips[0].species;
  const cat = { name: ['Old name'], clade: ['Mammals'], libraries: [3], studies: [1], collection: ['all_samples-X'], experiment: [null],
    display: ['Shown <b>'], binomial: [tip0], common_name: ['human'], taxid: ['9606'], lineage: ['Chordata'], strain: ['NA'] };
  const rs = H.catalogRows(cat);
  assert.strictEqual(rs[0].taxid, '9606'); assert.ok(!('strain' in rs[0]), 'NA fields dropped');
  const jj = H.joinTips(tree, rs);
  assert.strictEqual(jj.tips[0].libraries, 3, 'joined by binomial'); assert.strictEqual(jj.extra.length, 0);
  const txt = H.tipText(jj.tips[0], '#000');
  assert.match(txt, /Shown &lt;b&gt;/); assert.match(txt, /<dt>Taxid<\/dt><dd>9606<\/dd>/); assert.match(txt, /human/);
  assert.match(H.tipText(Object.assign({}, jj.tips[0], { info: null }), '#000'), new RegExp(`<b><i>${tip0}</i></b>`));
  console.log('OK species_info hover');
}
// wheel names: the build's label wins (Synechocystis instead of "S. pcc6803"); credits link every licence
{
  const labs = nodes.filter(n => /rc-home-label/.test(n.attrs.class || '')).map(n => n.textContent);
  assert.ok(labs.includes('Synechocystis') && !labs.includes('S. pcc6803') && labs.includes('H. sapiens'));
  // emphasis (most-studied species): the tip's scale enlarges its name, every other name keeps the layer's font size
  const nameOf = t => t.label || t.species.replace(/^(\S)\S* /, '$1. '), fs = tree.geom.FS;
  const want = new Map(tree.tips.filter(t => t.scale && t.scale !== 1).map(t => [nameOf(t), `${(fs * t.scale).toFixed(2)}px`]));
  const labEls = nodes.filter(n => (n.attrs.class || '').split(' ').includes('rc-home-label'));
  assert.strictEqual(labEls.length, tree.tips.length);
  labEls.forEach(l => assert.strictEqual(l.style.fontSize, want.get(l.textContent), `font size of ${l.textContent}`));
  if (tree.emphasis) assert.strictEqual(want.get('H. sapiens'), `${(fs * tree.emphasis.top_text_scale).toFixed(2)}px`, 'human name emphasised');
  const cr = new Node('details'); cr.setAttribute('id', 'rc-home-credits'); const para = new Node('p'); cr.appendChild(para);
  cr.querySelector = sel => sel === 'p' ? para : null; root.appendChild(cr);
  H.drawCredits(root, tree);
  const links = para.childNodes.filter(n => n.tagName === 'a'), files = new Set(tree.icons.map(ic => ic.file));
  assert.strictEqual(links.length, 1 + 2 * files.size, 'PhyloPic + image and licence link per shipped image');
  const sa = tree.icons.filter(ic => ic.licence === 'CC BY-SA');
  assert.ok(sa.length > 0 && sa.every(ic => /creativecommons\.org\/licenses\/by-sa\/\d/.test(ic.licence_url) && /^CC BY-SA \d/.test(ic.licence_label)));
  assert.ok(sa.every(ic => links.some(a => a.href === ic.licence_url && a.textContent === ic.licence_label)), 'share-alike licence linked');
  assert.ok(tree.icons.every(ic => !/nc|nd/i.test(ic.licence + ic.licence_url)), 'no NC / ND image');
  assert.match(para.textContent, /share-alike licence/);
  console.log(`OK credits: ${files.size} images, ${sa.length} CC BY-SA`);
}

