// Back-link check (phase 3, T6): after a jump the target page shows "‹ Back to <origin>"; a click returns.
//   RC_APP_URL=... node tests/manual/back_link.cjs [desktop|phone] [shots]
const { check, idle, tab, nav, open, shot, visibleText, run } = require('./rc_lib.cjs');
run(async ctx => {
  let page = await open(ctx, '?level=translons&organism=Homo%20sapiens&translon=pep1', 2500);
  await page.waitForSelector('#predicted_translons-jump_megabrowser', { state: 'visible', timeout: 90000 });
  check(!(await page.isVisible('#rc_back_link')), 'no back-link on a page opened by a link');
  await page.click('#predicted_translons-jump_megabrowser');
  await page.waitForSelector('#rc_back_link', { state: 'visible', timeout: 30000 });
  const text = await visibleText(page, '#rc_back_link');
  check(/Back to Translon card pep1/.test(text), `back-link text: "${text.trim()}"`);
  check(await tab(page) === 'MegaBrowser', 'on the Heatmap page');
  await page.waitForTimeout(600); await shot(page, 'back_link_heatmap');
  await page.click('#rc_back_link'); await idle(page, 1500);
  const card = await visibleText(page, '.tab-pane.active[data-value="Predicted Translons"]');
  check(await tab(page) === 'Predicted Translons' && /SAMD11 uORF/.test(card), 'click -> Translons tab with the card "SAMD11 uORF"');
  check(!(await page.isVisible('#rc_back_link')), 'back-link gone on the origin page');
  await shot(page, 'back_link_returned');
  // jump again, then leave by the navbar: the link is forgotten
  await page.click('#predicted_translons-jump_metaloci'); await page.waitForSelector('#rc_back_link', { state: 'visible', timeout: 30000 });
  check(/Back to Translon card pep1/.test(await visibleText(page, '#rc_back_link')), 'card -> Meta-loci shows the back-link');
  await nav(page, 'tutorial'); await page.waitForTimeout(500);
  check(!(await page.isVisible('#rc_back_link')), 'navbar navigation clears the back-link');
  await page.close();
  // from= in a link names the origin
  page = await open(ctx, '?level=qc&run=SRR14421803&from=data', 2500);
  await page.waitForSelector('#rc_back_link', { state: 'visible', timeout: 60000 }).catch(() => {});
  check(/Back to Data/.test(await visibleText(page, '#rc_back_link')), 'from=data -> "Back to Data"');
  await shot(page, 'back_link_from');
});
