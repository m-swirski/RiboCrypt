// Shared helpers of the phase 3 workflow checks (history.cjs has its own copy; newer scripts use this).
//   RC_APP_URL=http://127.0.0.1:7796/ node tests/manual/<script>.cjs [desktop|phone] [shots dir]
const { chromium } = require(process.env.RC_PLAYWRIGHT || '/tmp/ribocrypt_browser_bench/node_modules/playwright');
const base = (process.env.RC_APP_URL || 'http://127.0.0.1:7789/').replace(/\/?$/, '/');
const mode = process.argv[2] || 'desktop', shots = process.argv[3];
const PHONE_UA = 'Mozilla/5.0 (Linux; Android 14; Pixel 8) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0 Mobile Safari/537.36';
let failures = 0;
const check = (ok, msg) => { console.log(`${ok ? 'OK  ' : 'FAIL'} [${mode}] ${msg}`); if (!ok) failures++; return ok; };
async function idle(page, ms = 1500, timeout = 90000) {
  await page.waitForFunction(() => window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected(), null, { timeout: 60000 });
  const t0 = Date.now(); let quiet = 0;
  while (Date.now() - t0 < timeout) {
    const busy = await page.evaluate(() => document.documentElement.classList.contains('shiny-busy'));
    quiet = busy ? 0 : quiet + 250; if (quiet >= ms) return; await page.waitForTimeout(250);
  }
}
const tab = page => page.evaluate(() => Shiny.shinyapp.$inputValues.navbarID);
const input = (page, id) => page.evaluate(i => Shiny.shinyapp.$inputValues[i], id);
async function nav(page, value) { await page.evaluate(v => document.querySelector(`#navbarID a[data-value="${v}"]`).click(), value); await idle(page); }
async function open(ctx, path, ms) { const page = await ctx.newPage(); await page.goto(base + path, { timeout: 120000 }); await idle(page, ms); return page; }
const shot = async (page, name, full = false) => { if (shots) await page.screenshot({ path: `${shots}/${name}_${mode}.png`, fullPage: full }); };
const visibleText = (page, sel = 'body') => page.evaluate(s => { const e = document.querySelector(s); return e ? e.innerText : ''; }, sel);
// a drawn plotly plot inside `sel` (data present and visible)
const plotDrawn = (page, sel, timeout = 60000) => page.waitForFunction(s => { const p = document.querySelector(s);
  const g = p && (p.classList.contains('js-plotly-plot') ? p : p.querySelector('.js-plotly-plot'));
  return !!(g && g.data && g.data.length && g.offsetParent !== null); }, sel, { timeout }).then(() => true).catch(() => false);
async function run(fn, contextOptions = {}) {
  const browser = await chromium.launch({ args: ['--no-sandbox', '--use-gl=swiftshader', '--enable-unsafe-swiftshader'] });
  const ctx = await browser.newContext(Object.assign(mode === 'phone'
    ? { viewport: { width: 412, height: 915 }, userAgent: PHONE_UA, isMobile: true, hasTouch: true }
    : { viewport: { width: 1600, height: 1000 } }, contextOptions));
  try { await fn(ctx, browser); } catch (e) { check(false, 'exception ' + e.message.split('\n')[0]); }
  await browser.close();
  process.exit(failures ? 1 : 0);
}
module.exports = { base, mode, shots, check, idle, tab, input, nav, open, shot, visibleText, plotDrawn, run };
