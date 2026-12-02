// Every navbar dropdown item is visible, not covered by the sticky context bar (#rc-context-bar) and clickable,
// and the tab it opens renders; no dropdown is left open after arriving by URL.
//   RC_APP_URL=http://127.0.0.1:7799/ node tests/manual/navbar_dropdowns.cjs [desktop|phone] [shots dir]
const { check, idle, tab, open, shot, run } = require('./p1_lib.cjs');
// item under the centre of `sel`'s n-th dropdown item: is it the item itself (not the bar or anything else)?
const probe = (page, value) => page.evaluate(v => {
  const a = document.querySelector(`#navbarID a.dropdown-item[data-value="${v}"]`);
  a.scrollIntoView({ block: 'nearest' });
  const r = a.getBoundingClientRect();
  const hit = pt => { const e = document.elementFromPoint(pt[0], pt[1]); return !!e && (e === a || a.contains(e)); };
  const pts = [[r.left + r.width / 2, r.top + r.height / 2], [r.left + 12, r.top + 4], [r.right - 12, r.bottom - 4]];
  const top = document.elementFromPoint(pts[0][0], pts[0][1]);
  return { visible: r.width > 20 && r.height > 10 && getComputedStyle(a).visibility === 'visible', uncovered: pts.every(hit),
           by: top ? (top.id || top.className || top.tagName).toString().slice(0, 60) : 'nothing', label: a.innerText.trim() };
}, value);
const rendered = (page, value) => page.evaluate(v => {
  const p = [...document.querySelectorAll('.tab-content > .tab-pane.active')].find(x => x.getAttribute('data-value') === v);
  return !!p && p.getBoundingClientRect().height > 40 && p.innerText.trim().length > 20;
}, value);
const openMenus = page => page.evaluate(() => document.querySelectorAll('#navbarID .dropdown-menu.show').length);
run(async ctx => {
  const page = await open(ctx, '#tutorial');
  const menus = await page.evaluate(() => [...document.querySelectorAll('#navbarID li.dropdown')].map(li => ({
    label: li.querySelector('.dropdown-toggle').innerText.trim(),
    items: [...li.querySelectorAll('a.dropdown-item[data-value]')].map(a => a.getAttribute('data-value')) })));
  check(menus.length >= 4, `navbar has ${menus.length} dropdown menus`);
  for (let m = 0; m < menus.length; m++) {
    const toggle = page.locator('#navbarID li.dropdown > .dropdown-toggle').nth(m);
    for (const value of menus[m].items) {
      // scrolled page: the bar is stuck to the top on desktop, the worst case for the first items
      await page.evaluate(() => window.scrollTo(0, 0));
      await toggle.click();
      await page.waitForSelector(`#navbarID a.dropdown-item[data-value="${value}"]`, { state: 'visible', timeout: 5000 });
      const s = await probe(page, value);
      check(s.visible && s.uncovered, `${menus[m].label} > ${s.label}: visible and not covered${s.uncovered ? '' : ' (covered by ' + s.by + ')'}`);
      if (m === 0 && value === menus[m].items[0]) await shot(page, 'navbar_dropdown_open');
      let clicked = true;
      await page.locator(`#navbarID a.dropdown-item[data-value="${value}"]`).click({ timeout: 5000 }).catch(() => { clicked = false; });
      await idle(page, 800, 60000);
      check(clicked && (await tab(page)) === value, `${menus[m].label} > ${s.label}: click opens tab ${value}`);
      check(await rendered(page, value), `${menus[m].label} > ${s.label}: page renders`);
      check((await openMenus(page)) === 0, `${menus[m].label} > ${s.label}: menu closed after the click`);
    }
  }
  await page.close();
  for (const url of ['?level=codon_atlas', '#gene_card?gene=ALB', '?level=global', '#MegaBrowser', '#Translation']) {
    const p = await open(ctx, url, 2500);
    check((await openMenus(p)) === 0, `no dropdown left open after arriving by ${url}`);
    await shot(p, 'arrive_' + url.replace(/[^a-z_A-Z]+/g, '_'));
    await p.close();
  }
});
