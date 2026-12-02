// Speed budget of the whole app: one row per page x device x cold/warm, written as CSV.
//
//   node tests/manual/speed_budget.cjs <port> [--out speed.csv] [--modes desktop,phone] [--pages id,id]
//        [--warm 2] [--restart "<command>"] [--rprof-dir <dir>] [--timeout 120] [--shots <dir>] [--legacy]
//
// Without --restart every visit is a new browser session against the running app ("warm": the R
// process has served the page before; the first visit is reported as "first"). With --restart the
// command is run before each page x device ("cold" = first session of a fresh R process); it gets
// RC_V2_PORT and RC_V2_RPROF (path for an Rprof file of that process, see speed_budget_profile.R)
// in its environment and must return once it has launched the app; the driver waits for HTTP 200
// and reports the wait as app_start_s.
//
// Columns: page, mode, state, app_start_s, html_ms (GET / complete), fcp_ms (first contentful
// paint), tab_ms (the page's tab is the active one), main_ms (main plot / table drawn, from
// navigation start), settle_ms (Shiny idle for 1 s), ws_kb / ws_max_kb / ws_frames (websocket
// frames received until settle), http_kb (encoded transfer of HTML + assets), rss_mb / hwm_mb
// (R process), ok (budget met), note.
// Budget (BUDGET below): warm fcp < 1 s, warm main < 2 s, cold main < 5 s, websocket < 1 MB.
// Playwright: /tmp/ribocrypt_browser_bench/node_modules/playwright (override: PLAYWRIGHT_DIR).
const fs = require('fs');
const { execSync, spawnSync } = require('child_process');
const { chromium } = require(process.env.PLAYWRIGHT_DIR || '/tmp/ribocrypt_browser_bench/node_modules/playwright');

const args = process.argv.slice(2);
const port = args[0] || '7797';
const opt = (k, d) => { const i = args.indexOf('--' + k); return i > 0 && args[i + 1] !== undefined ? args[i + 1] : d; };
const out = opt('out', `speed_budget_${port}.csv`);
const modes = opt('modes', 'desktop,phone').split(',');
const only = opt('pages', '') ? opt('pages', '').split(',') : null;
const nWarm = parseInt(opt('warm', '2'), 10);
const restart = opt('restart', null);
const TIMEOUT = parseInt(opt('timeout', '120'), 10) * 1000;
const shots = opt('shots', null);
const base = `http://127.0.0.1:${port}/`;
const PHONE_UA = 'Mozilla/5.0 (Linux; Android 14; Pixel 8) AppleWebKit/537.36 (KHTML, like Gecko) Chrome/120.0 Mobile Safari/537.36';
const BUDGET = { fcp_warm: 1000, main_warm: 2000, main_cold: 5000, ws_kb: 1024 };
const HUMAN = 'all_samples-Homo_sapiens';
const SUBSET = 'eJxVz8sKwjAQBdBfkVl30dS-d4KIKEipggvpItpQAnmUxApS-u9m3Ogsz73DMDPDSzgvrYH6xroIrBu4kV4Hwt5qu_J8lMJ4CJ22PVfy-cau3TUYKX4XCt20h9OmSIqkKjH3dnIPgYXmZuIKM-t64TA6biGC6wWzwdlp9FDPGIbq3LYsTRNWxlmY-SknKohKoupfLCZaE6VEGVFOVBB9Hwznk3PJ6piuZkQJdMvyASG1X0s';

// ready: CSS selectors, any of which counts as "main content drawn". A plotly element counts once it
// has data and an svg / canvas; a table once it has a body row; anything else once it is visible.
// click: buttons pressed (once each, when they become visible) before the main content can appear.
// Add alternatives when a page gets new ids: the first selector that is drawn wins.
const PAGES = [
  { id: 'home', url: '#home', tab: 'home', ready: ['#rc-home-atlas .rc-home-hit', '#rc-home-list .rc-home-row'] },
  { id: 'select', url: `?level=select&collection=${HUMAN}`, tab: 'Observatory',
    ready: ['[id$="libraries_umap_plot"]', '#observatory-selector canvas', '[data-value="Observatory"] canvas'] },
  { id: 'selection_report', url: `?level=global&subset=${SUBSET}&collection=${HUMAN}`, tab: 'global', click: ['#subset_report-open'], once: true,
    ready: ['.modal.show .modal-body table', '.modal.show .modal-body .js-plotly-plot', '.modal.show .modal-body .rc-card', '.modal.show .modal-body'], optional: true },
  { id: 'gene_card', url: '?level=gene_card&locus=ENST00000337304', tab: 'gene_card', ready: ['#gene_card-expression'], optional: true },
  { id: 'browser', url: '?dff=all_merged-Homo_sapiens&gene=ATF4-ENSG00000128272&go=TRUE', tab: 'browser', ready: ['#browser-c'] },
  { id: 'browse_collection', url: '?level=single_locus&target=browser&locus=ENST00000337304', tab: 'Observatory',
    ready: ['#observatory-browser_obs-browser_plot'] },
  { id: 'megabrowser', url: `?level=single_locus&target=megabrowser&locus=ENST00000337304&collection=${HUMAN}`, tab: 'MegaBrowser',
    ready: ['#browser_allsamp-myPlotlyPlot'] },
  { id: 'ortholog', url: '?level=single_locus&target=ortholog&locus=ENSG00000100219', tab: 'ortholog', click: ['#ortholog-go'],
    ready: ['#ortholog-plot'] },
  { id: 'meta_loci', url: '?level=meta_loci&locus_set=stored%3ATIS', tab: 'metalocus', ready: ['#metalocus-heatmap'] },
  { id: 'global_metrics', url: `?level=global&collection=${HUMAN}`, tab: 'global', ready: ['#global-scatter'] },
  // two groups (WT / KD libraries of PRJNA727298) so the comparison has something to compute
  { id: 'differential', url: `?level=global&subset=${SUBSET}&collection=${HUMAN}`, tab: 'global', click: ['a[data-value="Differential"]'], once: true,
    ready: ['#global-de-plot', '#global-metric_diff', '[id^="differential"] .js-plotly-plot', '[id^="global-diff"]'] },
  { id: 'codon_atlas', url: '?level=codon_atlas', tab: 'codon_atlas', optional: true,
    ready: ['#codon_atlas-grid', '[id^="codon_atlas"].js-plotly-plot', '[id^="codon_atlas"] .js-plotly-plot'] },
  // Single-experiment pages on the default merged experiment (--legacy): slow and memory hungry by design of the
  // old pages (codon: > 20 GB on the human merged track), so they are not part of the default run.
  { id: 'deg_experiment', url: '#Differential%20expression', tab: 'Differential expression', click: ['#DEG-go'], ready: ['#DEG-c'], legacy: true },
  { id: 'codon_experiment', url: '#Codon%20dwell%20time', tab: 'Codon dwell time', click: ['#Codon-go'], ready: ['#Codon-c'], legacy: true },
  { id: 'motif_experiment', url: '#Motif%20metaplot', tab: 'Motif metaplot', click: ['#Heatmap-go'], ready: ['#Heatmap-c'], legacy: true },
  { id: 'translons_atlas', url: '?level=translons', tab: 'Predicted Translons', ready: ['#predicted_translons-atlas_plot'] },
  { id: 'translons_table', url: '?level=translons&organism=Homo%20sapiens', tab: 'Predicted Translons',
    ready: ['#predicted_translons-translon_table'] },
  { id: 'translons_card', url: '?level=translons&organism=Homo%20sapiens&translon=pep1', tab: 'Predicted Translons',
    ready: ['#predicted_translons-card h4', '#predicted_translons-card_ti', '#predicted_translons-jump_browser'] },
  { id: 'qc_library', url: '?level=qc&run=SRR14421803', tab: 'qc', ready: ['#qc-lib_frames'] },
  { id: 'qc_study', url: '?level=qc&study=PRJNA727298-homo_sapiens', tab: 'qc', ready: ['#qc-study_frame_strip'] },
  { id: 'qc_collection', url: '?level=qc', tab: 'qc', ready: ['#qc-scatter'] },
  { id: 'samples', url: '#Samples', tab: 'Samples', ready: ['#sample_info-sample_info'] },
  { id: 'studies', url: '#Studies', tab: 'Studies', ready: ['#study_info-metadata'] },
  { id: 'census', url: '#census', tab: 'census', ready: ['#census-growth'], optional: true },
  { id: 'showcase', url: '#showcase', tab: 'showcase', ready: ['[data-value="showcase"] .card', '[data-value="showcase"] a', '[data-value="showcase"] h3', '[data-value="showcase"] h4'], optional: true },
  { id: 'tutorial', url: '#tutorial', tab: 'tutorial', ready: ['.rc-tutorial a', '[data-value="tutorial"] h2', '[data-value="tutorial"] h3'] },
];

const sleep = ms => new Promise(r => setTimeout(r, ms));
function appPid() {
  // pid of the R process listening on the port (no ss / lsof needed): socket inode from /proc/net/tcp
  if (process.env.RC_APP_PID) return process.env.RC_APP_PID;
  try {
    const hex = parseInt(port, 10).toString(16).toUpperCase().padStart(4, '0');
    const line = fs.readFileSync('/proc/net/tcp', 'utf8').split('\n').map(l => l.trim().split(/\s+/))
      .find(f => f[1] && f[1].endsWith(':' + hex) && f[3] === '0A');
    if (!line) return null;
    const want = `socket:[${line[9]}]`;
    for (const pid of fs.readdirSync('/proc').filter(d => /^\d+$/.test(d))) {
      try {
        if (fs.readFileSync(`/proc/${pid}/comm`, 'utf8').trim() !== 'R') continue;
        for (const fd of fs.readdirSync(`/proc/${pid}/fd`)) if (fs.readlinkSync(`/proc/${pid}/fd/${fd}`) === want) return pid;
      } catch (e) { /* not ours */ }
    }
  } catch (e) { /* fall through */ }
  return null;
}
function mem(pid) {
  try {
    const s = fs.readFileSync(`/proc/${pid}/status`, 'utf8');
    const g = k => Math.round(parseInt(s.match(new RegExp(k + ':\\s+(\\d+)'))[1], 10) / 1024);
    return { rss: g('VmRSS'), hwm: g('VmHWM') };
  } catch (e) { return { rss: '', hwm: '' }; }
}
async function httpUp(ms) {
  const t0 = Date.now();
  while (Date.now() - t0 < ms) {
    try { const r = await fetch(base); if (r.status === 200) { await r.arrayBuffer(); return (Date.now() - t0) / 1000; } } catch (e) { /* not up */ }
    await sleep(250);
  }
  return null;
}

// Runs in the page: is one of the selectors drawn?
function drawn(sels) {
  const vis = e => !!(e && (e.offsetParent !== null || e.getClientRects().length));
  for (const s of sels) {
    for (const e of document.querySelectorAll(s)) {
      if (!vis(e)) continue;
      if (e.classList.contains('shiny-output-error') && !e.classList.contains('shiny-output-error-validation')) return 'ERROR ' + s;
      if (e.classList.contains('js-plotly-plot') || e.classList.contains('plotly')) {
        if (e.data && e.data.length && e._fullLayout && (e.querySelector('.main-svg') || e.querySelector('canvas'))) return s;
        continue;
      }
      if (e.classList.contains('datatables') || e.querySelector(':scope table')) {
        if (e.querySelector('tbody tr td')) return s;
        continue;
      }
      if (e.classList.contains('shiny-html-output') && !e.textContent.trim() && !e.children.length) continue;
      return s;
    }
  }
  return false;
}

async function visit(browser, pg, mode, shot) {
  const timeout = pg.optional ? Math.min(TIMEOUT, 45000) : TIMEOUT;
  const ctx = await browser.newContext(mode === 'phone'
    ? { viewport: { width: 412, height: 915 }, userAgent: PHONE_UA, isMobile: true, hasTouch: true }
    : { viewport: { width: 1600, height: 1000 } });
  const page = await ctx.newPage();
  const r = { ws: 0, wsMax: 0, frames: 0, http: 0, note: '' };
  page.on('websocket', ws => ws.on('framereceived', f => {
    const n = Buffer.byteLength(f.payload || ''); r.ws += n; r.frames++; if (n > r.wsMax) r.wsMax = n;
  }));
  const cdp = await ctx.newCDPSession(page);
  await cdp.send('Network.enable');
  cdp.on('Network.loadingFinished', e => { r.http += e.encodedDataLength || 0; });
  page.on('pageerror', e => { r.note += ' pageerror:' + e.message.slice(0, 80); });
  const t0 = Date.now();
  let stop = false;
  try {
    await page.goto(base + pg.url, { timeout, waitUntil: 'commit' });
    await page.waitForFunction(() => document.readyState !== 'loading', null, { timeout });
    r.html = await page.evaluate(() => { const n = performance.getEntriesByType('navigation')[0]; return n ? Math.round(n.responseEnd) : null; });
    const tabs = [].concat(pg.tab);
    const tabP = page.waitForFunction(tabs => {
      const pane = [...document.querySelectorAll('.tab-pane.active')].find(p => p.parentElement && p.parentElement.closest('.tab-pane') === null);
      return !!pane && tabs.includes(pane.getAttribute('data-value')) && window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected();
    }, tabs, { timeout, polling: 50 }).then(() => { r.tab = Date.now() - t0; }).catch(() => { r.note += ' tab not shown'; });
    // press the page's buttons once they are visible; press again every 3 s while nothing is drawn
    // and Shiny is idle (a Plot pressed before the page's selectors are filled can be ignored)
    const clicks = (pg.click || []).map(async sel => {
      try {
        await tabP;
        const loc = page.locator(sel).first();
        await loc.waitFor({ state: 'visible', timeout });
        let n = 0;
        while (!stop && !(await page.evaluate(drawn, pg.ready))) {
          const busy = await page.evaluate(() => document.documentElement.classList.contains('shiny-busy'));
          if (!busy && !(pg.once && n)) { await loc.click({ timeout: 10000 }); n++; }
          for (let i = 0; i < 30 && !stop; i++) await sleep(100);
        }
        if (n > 1) r.note += ` ${sel} pressed ${n}x`;
      } catch (e) { if (!stop) r.note += ' click failed ' + sel; }
    });
    const hit = await page.waitForFunction(drawn, pg.ready, { timeout, polling: 50 });
    r.main = Date.now() - t0; stop = true;
    const which = await hit.jsonValue();
    if (String(which).startsWith('ERROR')) r.note += ' ' + which;
    await Promise.all(clicks); await tabP;
    r.fcp = await page.evaluate(() => { const e = performance.getEntriesByName('first-contentful-paint')[0]; return e ? Math.round(e.startTime) : null; });
    // settle: Shiny idle for 1 s (at most 30 s more)
    let quiet = 0; const ts = Date.now();
    while (quiet < 1000 && Date.now() - ts < 30000) {
      const busy = await page.evaluate(() => document.documentElement.classList.contains('shiny-busy'));
      quiet = busy ? 0 : quiet + 100; await sleep(100);
    }
    r.settle = Date.now() - t0 - 1000;
    if (shot) await page.screenshot({ path: shot });
  } catch (e) {
    stop = true;
    r.note += ' ' + String(e.message || e).split('\n')[0].slice(0, 120);
    if (shot) await page.screenshot({ path: shot }).catch(() => {});
  }
  await ctx.close();
  return r;
}

(async () => {
  const cols = ['page', 'mode', 'state', 'app_start_s', 'html_ms', 'fcp_ms', 'tab_ms', 'main_ms', 'settle_ms', 'ws_kb', 'ws_max_kb',
    'ws_frames', 'http_kb', 'rss_mb', 'hwm_mb', 'ok', 'note'];
  fs.writeFileSync(out, cols.join(',') + '\n');
  const browser = await chromium.launch({ args: ['--no-sandbox', '--use-gl=swiftshader', '--enable-unsafe-swiftshader'] });
  const pages = PAGES.filter(p => only ? only.includes(p.id) : (!p.legacy || args.includes('--legacy')));
  const row = (pg, mode, state, start, r) => {
    const m = mem(appPid());
    const kb = x => Math.round(x / 1024);
    const viol = [];
    if (r.main === undefined) viol.push('no main');
    else if (state === 'cold' ? r.main > BUDGET.main_cold : r.main > BUDGET.main_warm) viol.push('main');
    if (state !== 'cold' && r.fcp > BUDGET.fcp_warm) viol.push('fcp');
    if (kb(r.ws) > BUDGET.ws_kb) viol.push('payload');
    const v = [pg.id, mode, state, start === null ? '' : start.toFixed(1), r.html ?? '', r.fcp ?? '', r.tab ?? '', r.main ?? '', r.settle ?? '',
      kb(r.ws), kb(r.wsMax), r.frames, kb(r.http), m.rss, m.hwm, viol.length ? 'VIOLATION ' + viol.join('+') : 'ok',
      '"' + r.note.trim().replace(/"/g, "'") + '"'];
    fs.appendFileSync(out, v.join(',') + '\n');
    console.log(v.join(','));
  };
  for (const pg of pages) {
    for (const mode of modes) {
      let start = null, first = 'first';
      if (restart) {
        const rprof = opt('rprof-dir', null) ? `${opt('rprof-dir', null)}/${pg.id}_${mode}.rprof` : '';
        const t0 = Date.now();
        const s = spawnSync('bash', ['-c', restart], { env: { ...process.env, RC_V2_PORT: port, RC_V2_RPROF: rprof }, stdio: 'ignore' });
        if (s.status !== 0) console.error('restart command failed for', pg.id);
        const up = await httpUp(180000);
        start = up === null ? null : (Date.now() - t0) / 1000;
        first = 'cold';
      }
      const shot = (st) => shots ? `${shots}/${pg.id}_${mode}_${st}.png` : null;
      row(pg, mode, first, start, await visit(browser, pg, mode, shot(first)));
      let best = null;
      for (let i = 0; i < nWarm; i++) {
        const r = await visit(browser, pg, mode, i === nWarm - 1 ? shot('warm') : null);
        if (best === null || (r.main !== undefined && (best.main === undefined || r.main < best.main))) best = r;
      }
      if (best) row(pg, mode, 'warm', null, best);
    }
  }
  await browser.close();
})();
