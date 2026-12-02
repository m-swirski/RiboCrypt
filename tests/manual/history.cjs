// Browser history check (phase 3, T3): Back / Forward follow the app; one history entry per tab switch.
//   RC_APP_URL=http://127.0.0.1:7796/ node tests/manual/history.cjs [desktop|phone] [shots dir]
// Exit code 1 on any failure.
const { chromium } = require(process.env.RC_PLAYWRIGHT || '/tmp/ribocrypt_browser_bench/node_modules/playwright');
const base = (process.env.RC_APP_URL || 'http://127.0.0.1:7789/').replace(/\/?$/, '/');
const mode = process.argv[2] || 'desktop', shots = process.argv[3];
const PHONE_UA = 'Mozilla/5.0 (Linux; Android 14; Pixel 8) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0 Mobile Safari/537.36';
let failures = 0;
const check = (ok, msg) => { console.log(`${ok ? 'OK  ' : 'FAIL'} [${mode}] ${msg}`); if (!ok) failures++; };
async function idle(page, ms = 1500, timeout = 90000) {
  await page.waitForFunction(() => window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected(), null, { timeout: 60000 });
  const t0 = Date.now(); let quiet = 0;
  while (Date.now() - t0 < timeout) {
    const busy = await page.evaluate(() => document.documentElement.classList.contains('shiny-busy'));
    quiet = busy ? 0 : quiet + 250; if (quiet >= ms) return; await page.waitForTimeout(250);
  }
}
const pane = page => page.evaluate(() => Shiny.shinyapp.$inputValues.navbarID);  // active navbar tab value
const hash = page => page.evaluate(() => decodeURIComponent(location.hash));
async function nav(page, value) {  // click a navbar entry (opens its dropdown when needed)
  await page.evaluate(v => { const a = document.querySelector(`#navbarID a[data-value="${v}"]`); a.click(); }, value);
  await idle(page);
}
async function back(page) { await page.evaluate(() => history.back()); await page.waitForTimeout(800); await idle(page); }
async function fwd(page) { await page.evaluate(() => history.forward()); await page.waitForTimeout(800); await idle(page); }

(async () => {
  const browser = await chromium.launch({ args: ['--no-sandbox', '--use-gl=swiftshader', '--enable-unsafe-swiftshader'] });
  const ctx = await browser.newContext(mode === 'phone'
    ? { viewport: { width: 412, height: 915 }, userAgent: PHONE_UA, isMobile: true, hasTouch: true }
    : { viewport: { width: 1600, height: 1000 } });
  try {
    let page = await ctx.newPage();
    await page.goto(base, { timeout: 120000 }); await idle(page);
    const landing = await pane(page);
    await nav(page, 'qc'); check(await pane(page) === 'qc' && (await hash(page)) === '#qc', `navbar QC -> pane qc, hash ${await hash(page)}`);
    await nav(page, 'tutorial'); check(await pane(page) === 'tutorial', 'navbar Tutorial');
    await back(page); check(await pane(page) === 'qc' && (await hash(page)) === '#qc', `Back -> qc (pane ${await pane(page)}, hash ${await hash(page)})`);
    await back(page); check(await pane(page) === landing, `Back again -> landing tab ${landing} (pane ${await pane(page)}, url ${page.url()})`);
    await fwd(page); check(await pane(page) === 'qc', `Forward -> qc (pane ${await pane(page)})`);
    await fwd(page); check(await pane(page) === 'tutorial', `Forward -> tutorial (pane ${await pane(page)})`);
    if (shots) await page.screenshot({ path: `${shots}/history_${mode}_tabs.png` });
    await page.close();

    page = await ctx.newPage();
    await page.goto(base + '?level=translons&organism=Homo%20sapiens&translon=pep1', { timeout: 120000 }); await idle(page, 2500);
    await page.waitForSelector('#predicted_translons-jump_megabrowser', { state: 'visible', timeout: 60000 });
    check(await pane(page) === 'Predicted Translons', 'share link opens the translon card');
    check(/level=translons/.test(page.url()), `address bar keeps the share-link query (${page.url()})`);
    await page.click('#predicted_translons-jump_megabrowser'); await idle(page, 2500);
    check(await pane(page) === 'MegaBrowser', `card "MegaBrowser" -> pane ${await pane(page)}`);
    await back(page);
    const card = await page.evaluate(() => { const p = document.querySelector('.tab-pane.active[data-value="Predicted Translons"]'); return p ? p.innerText : ''; });
    check(await pane(page) === 'Predicted Translons' && /SAMD11 uORF/.test(card), `Back -> card of pep1 (SAMD11 uORF) visible (pane ${await pane(page)})`);
    if (shots) await page.screenshot({ path: `${shots}/history_${mode}_card_back.png` });
  } catch (e) { check(false, 'exception ' + e.message.split('\n')[0]); }
  await browser.close();
  process.exit(failures ? 1 : 0);
})();
