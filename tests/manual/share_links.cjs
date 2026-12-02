// Share-link grammar check (phase 3, T5): Copy link on Select and on the track view, mode / isoform / tab.
//   RC_APP_URL=... node tests/manual/share_links.cjs [desktop|phone] [shots]
const { check, idle, tab, input, open, shot, visibleText, plotDrawn, run, base } = require('./rc_lib.cjs');
run(async ctx => {
  // 1. Select: TISSUE = liver -> "Use as subset" -> "Copy link" -> open the link in a new context
  let page = await open(ctx, '?collection=all_samples-Homo_sapiens', 2500);
  check(await tab(page) === 'Observatory', 'collection link opens Select');
  const b = 'observatory-selector-subset_builder-';
  await page.waitForSelector(`#${b}filter_column`, { state: 'attached', timeout: 60000 });
  await page.waitForFunction(id => { const s = $('#' + id)[0].selectize; return s && Object.keys(s.options).includes('TISSUE'); }, b + 'filter_column', { timeout: 60000 });
  await page.evaluate(id => $('#' + id)[0].selectize.setValue('TISSUE'), b + 'filter_column');
  await idle(page);
  await page.waitForFunction(id => { const s = $('#' + id)[0].selectize; return s && Object.keys(s.options).includes('liver'); }, b + 'filter_values', { timeout: 60000 });
  await page.evaluate(id => $('#' + id)[0].selectize.setValue(['liver']), b + 'filter_values'); await idle(page);
  await page.evaluate(id => document.getElementById(id).click(), b + 'use_metadata'); await idle(page, 2000);
  const chip = await visibleText(page, '#rc-context-bar');
  const n = (chip.match(/([0-9,]+)/) || [])[1];
  check(/Metadata subset|liver/.test(chip), `selection active in the bar: "${chip.replace(/\s+/g, ' ').slice(0, 80)}"`);
  await page.evaluate(() => document.getElementById('share_select-copy').scrollIntoView({ block: 'center' }));
  await page.click('#share_select-copy'); await page.waitForSelector('#share_select-link input', { timeout: 15000 });
  const link = await page.inputValue('#share_select-link input');
  check(/level=select/.test(link) && /subset=/.test(link) && /collection=all_samples-Homo_sapiens/.test(link), `Select link: ${link.slice(0, 90)}...`);
  await shot(page, 'share_select');
  const p2 = await ctx.newPage(); await p2.goto(link.replace(/^https?:\/\/[^/]+\//, base), { timeout: 120000 }); await idle(p2, 2500);
  await p2.waitForFunction(() => /[0-9]/.test((document.querySelector('#rc-context-bar .rc-ctx-chip-n') || {}).innerText || ''), null, { timeout: 60000 }).catch(() => {});
  const chip2 = await visibleText(p2, '#rc-context-bar');
  const n2 = (chip2.match(/([0-9,]+)/) || [])[1];
  check(await tab(p2) === 'Observatory' && n2 === n && !/All libraries/.test(chip2), `link reopens Select with the selection (${n2} libraries, sent ${n}): "${chip2.replace(/\s+/g, ' ').slice(0, 70)}"`);
  await shot(p2, 'share_select_opened'); await p2.close(); await page.close();

  // 2. mode=tracks + gene + isoform -> track view with that isoform; Copy link there
  page = await open(ctx, '?level=single_locus&mode=tracks&locus=ENSG00000128272&isoform=ENST00000337304', 2500);
  check(await tab(page) === 'Observatory', `mode=tracks opens the track view (tab ${await tab(page)})`);
  await page.waitForFunction(() => Shiny.shinyapp.$inputValues['observatory-browser_obs-tx'] === 'ENST00000337304', null, { timeout: 60000 }).catch(() => {});
  check(await input(page, 'observatory-browser_obs-tx') === 'ENST00000337304', `isoform selected: ${await input(page, 'observatory-browser_obs-tx')}`);
  check(await plotDrawn(page, '#observatory-browser_obs-browser_plot', 90000), 'track plot drawn');
  await page.click('#share_tracks-copy'); await page.waitForSelector('#share_tracks-link input', { timeout: 15000 });
  const tl = await page.inputValue('#share_tracks-link input');
  check(/level=single_locus/.test(tl) && /target=browser/.test(tl) && /locus=ENST00000337304/.test(tl), `track view link: ${tl.slice(0, 110)}`);
  await shot(page, 'share_tracks'); await page.close();

  // 3. tab= opens a sub-tab
  page = await open(ctx, '?level=global&tab=Differential', 2500);
  check(await tab(page) === 'global' && await input(page, 'global-tabs') === 'Differential', `tab=Differential (global-tabs = ${await input(page, 'global-tabs')})`);
  await shot(page, 'share_global_tab'); await page.close();
  // 4. old forms
  page = await open(ctx, '?level=single_locus&target=browser&locus=ENST00000337304', 2500);
  check(await tab(page) === 'Observatory', 'old target=browser link still opens the track view');
  await page.close();
  page = await open(ctx, '#MegaBrowser?motif=TIS', 2500);
  check(await tab(page) === 'metalocus', `old #MegaBrowser?motif=TIS -> ${await tab(page)}`);
  await page.close();
  page = await open(ctx, '#FastQ%20report', 2000);
  check(await tab(page) === 'qc', `old #FastQ report -> ${await tab(page)}`);
});
