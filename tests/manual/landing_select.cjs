// Landing page and Select head. "/" opens Home; links that name a tab, a level or classic parameters are unchanged.
// Select: the Species picker shows species names (value = collection name); the filter link is a "Copy link" button.
//   RC_APP_URL=http://127.0.0.1:7799/ node tests/manual/landing_select.cjs [desktop|phone] [shots dir]
const { check, idle, tab, input, open, shot, text, run } = require('./p1_lib.cjs');
run(async ctx => {
  for (const [url, want] of [['', 'home'], ['#browser', 'browser'], ['#MegaBrowser', 'MegaBrowser'], ['?level=qc', 'qc'],
                             ['?dff=all_merged-Homo_sapiens&gene=ATF4-ENSG00000128272', 'browser'], ['#tutorial', 'tutorial']]) {
    const p = await open(ctx, url, 2000);
    check((await tab(p)) === want, `"/${url}" opens ${want} (got ${await tab(p)})`);
    if (url === '') { check((await p.evaluate(() => location.hash)) === '#home', 'bare address shows #home'); await shot(p, 'landing'); }
    await p.close();
  }
  const p = await open(ctx, '#Observatory', 3000);
  await p.waitForSelector('#observatory-selector-dff + .selectize-control .item', { timeout: 60000 });
  const shown = (await text(p, '#observatory-selector-dff + .selectize-control .item')).trim();
  check(/^Homo sapiens/.test(shown) && !/all_samples/.test(shown), `Species picker shows the species name ("${shown}")`);
  check((await input(p, 'observatory-selector-dff')) === 'all_samples-Homo_sapiens', 'Species picker value is the collection name');
  await p.locator('#observatory-selector-dff + .selectize-control .selectize-input').click();
  await p.waitForSelector('#observatory-selector-dff + .selectize-control .selectize-dropdown .option', { timeout: 20000 });
  const options = await p.evaluate(() => [...document.querySelectorAll('#observatory-selector-dff + .selectize-control .selectize-dropdown .option')].map(o => o.innerText.trim()));
  check(options.length > 3 && options.every(o => !/all_samples|_/.test(o)), `species options are names (${options.slice(0, 3).join(' | ')} ...)`);
  await p.keyboard.press('Escape');
  const link = p.locator('.rc-selection-link .rc-copy-recipe').first();
  check(await link.count() === 1, 'Selection panel has a Copy link button');
  const box = await p.evaluate(() => { const o = document.querySelector('.rc-selection-link .shiny-text-output'); const r = o.parentElement.getBoundingClientRect();
    return { w: r.width, h: r.height, button: document.querySelector('.rc-selection-link .rc-copy-recipe').innerText.trim() }; });
  check(box.w <= 1 && box.h <= 1 && box.button === 'Copy link', `no raw link text on screen (link box ${box.w}x${box.h}, button "${box.button}")`);
  const hidden = await p.evaluate(() => { const o = document.querySelector('.rc-selection-link .shiny-text-output'); return o ? o.textContent : ''; });
  check(/#Observatory\?explorer_recipe=/.test(hidden), 'the link behind the button is computed');
  await shot(p, 'select_head');
  await p.close();
});
