// Real-browser scroll regression check (desktop + Android user agent) against a running app.
//   RC_APP_URL=http://127.0.0.1:7789/ node tests/manual/scroll.cjs        (needs `playwright` + Chromium)
// For every main page: the mouse wheel (desktop) / a touch swipe (phone) scrolls the page when it is
// taller than the window, the page is never wider than the window, no modal leaves the body locked,
// and the wheel over a browser track plot scrolls the page without zooming the plot (scrollZoom off,
// as on master). Exit code 1 on any failure.
const { chromium } = require(process.env.RC_PLAYWRIGHT || 'playwright');
const base = (process.env.RC_APP_URL || 'http://127.0.0.1:7789/').replace(/\/?$/, '/');
const PHONE_UA = 'Mozilla/5.0 (Linux; Android 14; Pixel 8) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0 Mobile Safari/537.36';
const pages = [
  ['#home'], ['#Observatory'], ['#browser', 'go', 'browser-c'], ['#MegaBrowser', 'go'], ['#metalocus'],
  ['#global'], ['#Predicted%20Translons'], ['#qc'], ['#Samples'], ['#tutorial'],
];
let failures = 0;
const check = (ok, msg) => { console.log(`${ok ? 'OK  ' : 'FAIL'} ${msg}`); if (!ok) failures++; };

async function idle(page, ms = 2000, timeout = 90000) {
  await page.waitForFunction(() => window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected(), null, { timeout: 60000 });
  const t0 = Date.now(); let quiet = 0;
  while (Date.now() - t0 < timeout) {
    const busy = await page.evaluate(() => document.documentElement.classList.contains('shiny-busy'));
    quiet = busy ? 0 : quiet + 250; if (quiet >= ms) return; await page.waitForTimeout(250);
  }
}

async function scrollBy(page, mode, x, y, dy) {
  if (mode === 'phone') {
    const cdp = await page.context().newCDPSession(page);
    await cdp.send('Input.synthesizeScrollGesture', { x: Math.round(x), y: Math.round(y), yDistance: -dy, speed: 1500 });
  } else { await page.mouse.move(x, y); await page.mouse.wheel(0, dy); }
  await page.waitForTimeout(800);
}

(async () => {
  const browser = await chromium.launch({ args: ['--no-sandbox', '--use-gl=swiftshader', '--enable-unsafe-swiftshader'] });
  try {
    for (const mode of ['desktop', 'phone']) {
      for (const [hash, go, plotId] of pages) {
        const ctx = await browser.newContext(mode === 'phone'
          ? { viewport: { width: 412, height: 915 }, userAgent: PHONE_UA, isMobile: true, hasTouch: true }
          : { viewport: { width: 1600, height: 900 } });
        const page = await ctx.newPage();
        const label = `[${mode}] ${decodeURIComponent(hash)}`;
        try {
          await page.goto(base + hash, { timeout: 120000 }); await idle(page);
          if (go) {
            const btn = page.locator('.tab-pane.active button[id$="-go"]:visible').first();
            if (await btn.count()) await btn.click();
            await page.waitForFunction(() => [...document.querySelectorAll('.tab-pane.active .js-plotly-plot')]
              .some(p => p.data && p.data.length && p.offsetParent !== null), null, { timeout: 180000 }).catch(() => {});
            await idle(page);
          }
          await page.evaluate(() => window.scrollTo(0, 0)); await page.waitForTimeout(300);
          const m = await page.evaluate(() => ({ h: document.scrollingElement.scrollHeight, w: document.scrollingElement.scrollWidth,
            vh: window.innerHeight, vw: document.documentElement.clientWidth, body: getComputedStyle(document.body).overflowY,
            locked: document.body.classList.contains('modal-open') }));
          check(m.w <= m.vw + 1, `${label} page not wider than the window (${m.w} <= ${m.vw})`);
          check(!m.locked && m.body !== 'hidden', `${label} body not scroll-locked (overflow ${m.body})`);
          if (m.h > m.vh + 60) {
            await scrollBy(page, mode, mode === 'phone' ? 395 : 6, Math.round(m.vh * 0.6), 300);
            const y = await page.evaluate(() => window.scrollY);
            check(y > 0, `${label} ${mode === 'phone' ? 'swipe' : 'wheel'} scrolls the page (scrollY ${y})`);
          } else console.log(`skip ${label} page fits the window (${m.h} <= ${m.vh})`);
          if (plotId && mode === 'desktop') {
            // plot top 100 px below the window top, wheel 100 px into the plot (room left to scroll)
            const r = await page.evaluate((id) => { const p = document.getElementById(id); if (!p || !p._fullLayout) return null;
              window.scrollTo(0, 0); const top = p.getBoundingClientRect().top + window.scrollY;
              window.scrollTo(0, Math.max(0, top - 100)); const b = p.getBoundingClientRect();
              return { x: b.left + b.width / 2, y: b.top + 100, y0: window.scrollY,
                       max: document.scrollingElement.scrollHeight - window.innerHeight, xr: p._fullLayout.xaxis.range.slice() }; }, plotId);
            if (r && r.max - r.y0 < 20) console.log(`skip ${label} no room to scroll below the plot`);
            else if (r) {
              await page.waitForTimeout(300);
              await scrollBy(page, mode, r.x, r.y, 300);
              const a = await page.evaluate((id) => ({ y: window.scrollY, xr: document.getElementById(id)._fullLayout.xaxis.range }), plotId);
              check(a.y > r.y0 && JSON.stringify(a.xr) === JSON.stringify(r.xr),
                `${label} wheel over the track plot scrolls the page (scrollY ${r.y0} -> ${a.y}) and keeps the x range`);
            } else check(false, `${label} plot ${plotId} drawn`);
          }
        } catch (e) { check(false, `${label} ${e.message.split('\n')[0]}`); }
        await ctx.close();
      }
    }
  } finally { await browser.close(); }
  console.log(failures ? `${failures} failure(s)` : 'all scroll checks passed');
  process.exit(failures ? 1 : 0);
})();
