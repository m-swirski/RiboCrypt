// Onboarding (phase 3, T8): first-visit strip (remembered, not on shared links), "?" popover that stays on the
// page, "Read more" with back-link, and every tutorial state link opens a page.
//   RC_APP_URL=... node tests/manual/onboarding.cjs [desktop|phone] [shots] [links]
const { check, idle, tab, open, shot, visibleText, run, base, mode } = require('./rc_lib.cjs');
run(async ctx => {
  let page = await open(ctx, '#MegaBrowser', 1500);
  await page.waitForSelector('#rc-onboarding', { state: 'visible', timeout: 30000 }).catch(() => {});
  const strip = await visibleText(page, '#rc-onboarding');
  check(/New here\?/.test(strip) && /Show me an example/.test(strip) && /Got it/.test(strip), `strip on a first visit: "${strip.replace(/\s+/g, ' ').slice(0, 120)}"`);
  await shot(page, 'onboarding_strip');
  await page.click('#rc-onboarding-dismiss');
  check(!(await page.isVisible('#rc-onboarding')), '"Got it" hides the strip');
  await page.reload({ timeout: 120000 }); await idle(page, 1500); await page.waitForTimeout(1000);
  check(!(await page.isVisible('#rc-onboarding')), 'strip absent after a reload (remembered)');
  // "?" popover: stays on the page
  await page.waitForSelector('.tab-pane.active .rc-help-btn', { state: 'visible', timeout: 30000 });
  await page.click('.tab-pane.active .rc-help-btn');
  await page.waitForSelector('.rc-help-pop', { state: 'visible', timeout: 10000 });
  const pop = await visibleText(page, '.rc-help-pop');
  check(/Single locus/.test(pop) && /Read more in the tutorial/.test(pop) && await tab(page) === 'MegaBrowser', `"?" popover, tab unchanged: "${pop.replace(/\s+/g, ' ').slice(0, 110)}"`);
  await shot(page, 'onboarding_help_popover');
  await page.click('.rc-help-pop .rc-help-more'); await idle(page, 1200);
  await page.waitForFunction(() => { const e = document.getElementById('single-locus'); return e && e.getBoundingClientRect().top < 500; }, null, { timeout: 15000 }).catch(() => {});
  check(await tab(page) === 'tutorial', '"Read more" opens the tutorial');
  const y = await page.evaluate(() => { const e = document.getElementById('single-locus'); return e ? Math.round(e.getBoundingClientRect().top) : null; });
  check(y !== null && y < 500, `tutorial scrolled to the section (heading at y = ${y})`);
  check(/Back to Heatmap/.test(await visibleText(page, '#rc-back-holder')), 'back-link to the page the help was opened on');
  await shot(page, 'onboarding_read_more'); await page.close();
  // shared link in a fresh context: no strip
  const fresh = await ctx.browser().newContext(mode === 'phone' ? { viewport: { width: 412, height: 915 }, isMobile: true, hasTouch: true,
    userAgent: 'Mozilla/5.0 (Linux; Android 14; Pixel 8) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0 Mobile Safari/537.36' } : { viewport: { width: 1600, height: 1000 } });
  page = await fresh.newPage(); await page.goto(base + '?level=qc&run=SRR14421803', { timeout: 120000 }); await idle(page, 1500); await page.waitForTimeout(1000);
  check(!(await page.isVisible('#rc-onboarding')), 'no strip on a shared link (level= in the URL)');
  await page.close();
  // old "?" buttons (shinyhelper) open the popover too
  page = await fresh.newPage(); await page.goto(base + '?level=single_locus&locus=ENST00000337304', { timeout: 120000 }); await idle(page, 1500);
  const old = page.locator('.tab-pane.active .shinyhelper-container i:visible').first();
  if (await old.count()) {
    await old.click(); await page.waitForSelector('.rc-help-pop', { state: 'visible', timeout: 10000 }).catch(() => {});
    check(await page.isVisible('.rc-help-pop') && await tab(page) === 'MegaBrowser', 'old "?" button (gene select): popover, page not left');
    await shot(page, 'onboarding_old_help');
  } else check(false, 'no visible old "?" button found on the Heatmap page');
  await page.close();
  // tutorial: every state link opens a page of the app (no bad-link notice, a level tab or Select)
  if (process.argv[4] === 'links') {
    page = await fresh.newPage(); await page.goto(base + '#tutorial', { timeout: 120000 }); await idle(page, 1500);
    await page.waitForSelector('.rc-tutorial a[href^="?"]', { timeout: 30000 });
    const links = await page.evaluate(() => [...document.querySelectorAll('.rc-tutorial a[href^="?"]')].map(a => [a.getAttribute('href'), a.innerText]));
    check(links.length >= 24, `${links.length} tutorial state links`);
    await shot(page, 'onboarding_tutorial', false); await page.close();
    for (const [href, text] of links) {
      const p = await fresh.newPage(); await p.goto(base + href, { timeout: 120000 }); await idle(p, 1200, 60000);
      const t = await tab(p); const note = await visibleText(p, '#shiny-notification-panel');
      const expected = /level=select|^\?collection=/.test(href) ? 'Observatory' : null;
      check(t && t !== 'home' && !/not valid|incomplete|not found/i.test(note) && (!expected || t === expected), `tutorial link "${text}" -> tab ${t}${note && /not/.test(note) ? ' NOTE ' + note.trim().slice(0, 60) : ''}`);
      await p.close();
    }
  }
  await fresh.close();
});
