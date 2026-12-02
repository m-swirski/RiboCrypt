// Walk every navbar tab (plus a few deep links), screenshot each and report layout defects that can be measured:
// horizontal page scroll, visible elements that stick out of the viewport on the right, console errors.
//   RC_APP_URL=http://127.0.0.1:7799/ node tests/manual/walk_pages.cjs [desktop|phone] <shots dir>
// Exit code 1 when a page scrolls horizontally. Screenshots: <shots dir>/walk_<n>_<tab>_<mode>.png (look at them).
const { check, idle, tab, open, run, mode, shots } = require('./p1_lib.cjs');
const fs = require('fs');
const DEEP = ['?level=gene_card&locus=ALB', '?level=codon_atlas', '?level=data&study=PRJNA238879', '?level=global&tab=Differential',
              '?level=single_locus&target=megabrowser&locus=ENST00000337304', '?level=qc'];
const measure = page => page.evaluate(() => {
  const w = window.innerWidth, out = [];
  for (const e of document.querySelectorAll('.tab-content > .tab-pane.active *, #rc-context-bar *, .navbar *')) {
    const r = e.getBoundingClientRect();
    if (r.width < 4 || r.height < 4 || e.offsetParent === null) continue;
    if (r.right > w + 3 && r.left < w) {
      // inside a horizontal scroller (tables, plots with their own scroll) is fine
      let p = e.parentElement, scroller = false;
      while (p && p !== document.body) { const s = getComputedStyle(p); if (/(auto|scroll|hidden)/.test(s.overflowX)) { scroller = true; break; } p = p.parentElement; }
      if (!scroller) out.push((e.id ? '#' + e.id : e.tagName.toLowerCase() + '.' + String(e.className).split(' ')[0]) + ' right=' + Math.round(r.right));
    }
  }
  return { hscroll: document.documentElement.scrollWidth - w, overflow: [...new Set(out)].slice(0, 6),
           top: (() => { const p = [...document.querySelectorAll('.tab-content > .tab-pane.active')].find(x => x.offsetParent !== null); return p ? Math.round(p.getBoundingClientRect().top + scrollY) : -1; })() };
});
run(async ctx => {
  const errors = [];
  const page = await open(ctx, '#tutorial', 2000);
  page.on('console', m => { if (m.type() === 'error') errors.push(m.text().slice(0, 160)); });
  const values = await page.evaluate(() => [...document.querySelectorAll('#navbarID a[data-value]:not(.dropdown-toggle)')].map(a => a.getAttribute('data-value')));
  const report = [];
  let n = 0;
  const visit = async (p, name) => {
    await p.evaluate(() => window.scrollTo(0, 0));
    const m = await measure(p);
    n += 1;
    const file = `walk_${String(n).padStart(2, '0')}_${name.replace(/[^A-Za-z0-9_]+/g, '_')}_${mode}.png`;
    if (shots) await p.screenshot({ path: `${shots}/${file}`, fullPage: mode === 'phone', clip: undefined });
    report.push({ page: name, file, ...m });
    check(m.hscroll <= 1, `${name}: no horizontal page scroll (${m.hscroll} px)${m.overflow.length ? '; sticks out: ' + m.overflow.join(', ') : ''}`);
  };
  for (const v of values) {
    await page.evaluate(x => document.querySelector(`#navbarID a[data-value="${x}"]`).click(), v);
    await idle(page, 1500, 60000);
    await page.waitForTimeout(v === 'Observatory' || v === 'home' ? 4000 : 1200);
    check((await tab(page)) === v, `${v}: tab opens`);
    await visit(page, v);
  }
  await page.close();
  for (const url of DEEP) {
    const p = await open(ctx, url, 2500); await p.waitForTimeout(6000);
    await visit(p, 'link_' + url.replace(/^\?level=/, ''));
    await p.close();
  }
  if (shots) fs.writeFileSync(`${shots}/walk_${mode}.json`, JSON.stringify({ report, errors: [...new Set(errors)].slice(0, 20) }, null, 1));
  console.log(JSON.stringify([...new Set(errors)].slice(0, 10)));
});
