// Search box check (phase 3, T7 + T0): inline miss help, cleared after a jump, "/" focus, type badges,
// and the same search in the Home hero.   RC_APP_URL=... node tests/manual/search.cjs [desktop|phone] [shots]
const { check, idle, tab, open, shot, visibleText, run, mode } = require('./rc_lib.cjs');
run(async ctx => {
  let page = await open(ctx, '#tutorial');
  const q = '#app_search-query', box = '#app_search-suggest_box';
  await page.fill(q, 'nonsense123'); await page.press(q, 'Enter'); await page.waitForSelector(box + '.show', { timeout: 15000 });
  const miss = await visibleText(page, box);
  check(/Nothing found for 'nonsense123'/.test(miss) && /pep1/.test(miss), `miss help inline: "${miss.replace(/\s+/g, ' ').slice(0, 110)}"`);
  check(await tab(page) === 'tutorial', 'tab unchanged after a miss');
  await shot(page, 'search_miss');
  await page.fill(q, 'GAP'); await page.dispatchEvent(q, 'input'); await page.waitForSelector(box + ' .rc-search-item', { timeout: 15000 });
  const sug = await visibleText(page, box);
  check(/Gene/.test(sug) && /GAPDH/.test(sug) && /Single locus/.test(sug), `suggestions with a Gene badge and target: "${sug.replace(/\s+/g, ' ').slice(0, 90)}"`);
  await shot(page, 'search_suggest');
  await page.press(q, 'Escape');
  check(await page.inputValue(q) === '', 'Esc clears the box');
  await page.fill(q, 'SRR14421803'); await page.press(q, 'Enter'); await idle(page, 2000);
  check(await tab(page) === 'qc', `Run -> tab ${await tab(page)}`);
  check(await page.inputValue(q) === '', 'box cleared after the jump');
  await page.click(q); await page.keyboard.type('PRJNA727298'); await page.press(q, 'Enter'); await idle(page, 2000);
  check(await tab(page) === 'Studies', `study typed after a Run -> tab ${await tab(page)} (no "not found")`);
  if (mode === 'desktop') {
    await page.evaluate(() => document.activeElement.blur()); await page.locator('body').press('/');
    check(await page.evaluate(() => document.activeElement && document.activeElement.id) === 'app_search-query', '"/" focuses the search box');
  }
  await page.close();
  // Home: the same search as the entry point (the bar is hidden on Home)
  page = await open(ctx, '#home');
  const hq = '#app_search-query_home';
  check(await page.isVisible(hq) && !(await page.isVisible(q)), 'Home shows its search field; the bar search is hidden');
  await page.fill(hq, 'pep1'); await page.dispatchEvent(hq, 'input'); await page.waitForSelector('#app_search-suggest_box_home .rc-search-item', { timeout: 15000 });
  check(/Translon/.test(await visibleText(page, '#app_search-suggest_box_home')), 'Home suggestions carry the type badge');
  await shot(page, 'search_home');
  await page.fill(hq, 'ATF4'); await page.press(hq, 'Enter'); await idle(page, 2500);
  check(await tab(page) !== 'home', `Home search ATF4 jumps like the bar search (tab ${await tab(page)})`);
  check(await page.inputValue(hq) === '', 'Home box cleared after the jump');
  await shot(page, 'search_home_jump');
});
