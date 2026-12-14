// Browser driver of tests/testthat/test_e2e_megabrowser_6c.R (MegaBrowser, paper Fig. 6C).
// node megabrowser_e2e.cjs <app url> <out.json> <scenario[,scenario...]>
// Every scenario runs in a fresh page (= its own Shiny session) and clicks the real controls like a user. Each step
// writes {scenario, step, ms, error, state}; the R test asserts on the states. This file never asserts: it only waits
// (for the heatmap output to be re-sent and Shiny to be idle) and records. Needs @playwright/test + a Chromium build:
// NODE_PATH and PLAYWRIGHT_BROWSERS_PATH are set by the R test (default: the claude-megafst ribocrypt_ui_tester).
const fs = require('fs');
const { chromium } = require('@playwright/test');
const [U0, OUT, WHICH] = process.argv.slice(2);
const U = U0.replace(/\/?$/, '/');
const NS = 'browser_allsamp-';
const MAX = +(process.env.RC_E2E_STEP_MS || 240000);
const NOISE = /favicon|Failed to load resource|viewBox|GPU stall|WebGL|swiftshader/i;

// Record listeners: heatmap output values / errors (Shiny events), page errors, console errors.
const PROBE = () => {
  window.__mb = { n: 0, errors: [] };
  const hook = () => {
    if (!window.jQuery) return setTimeout(hook, 20);
    jQuery(document)
      .on('shiny:value', e => { if (e.name === 'browser_allsamp-myPlotlyPlot') window.__mb.n++; })
      // req()/validate() silences have an empty message: not errors
      .on('shiny:error', e => { const m = e.error && e.error.message; if (m) window.__mb.errors.push(e.name + ': ' + String(m).slice(0, 300)); });
  };
  hook();
};

const state = page => page.evaluate(ns => {
  const vis = e => !!e && e.offsetParent !== null;
  const traces = id => {
    const g = document.getElementById(ns + id);
    if (!g || !g.data) return null;
    return g.data.map(t => ({ type: t.type, name: t.name == null ? null : String(t.name), rows: t.meta && t.meta.rc_mega_rows,
                              n: Math.max(t.x ? t.x.length : 0, t.y ? t.y.length : 0), text: Array.isArray(t.text) ? t.text.slice(0, 50).map(String) : (t.text == null ? null : String(t.text).slice(0, 200)) }));
  };
  const val = k => window.Shiny && Shiny.shinyapp ? Shiny.shinyapp.$inputValues[ns + k] : undefined;
  const mid = document.getElementById(ns + 'myPlotlyPlot');
  return {
    mid: traces('myPlotlyPlot'), mid_visible: vis(mid), mid_layout_title: mid && mid.layout && mid.layout.title ? JSON.stringify(mid.layout.title).slice(0, 200) : null,
    top: traces('mb_top_summary'), bottom: traces('mb_bottom_gene'), side: traces('d'),
    counts: (document.getElementById(ns + 'display_counts') || {}).innerText || '',
    inputs: Object.fromEntries(['dff', 'gene', 'tx', 'normalization', 'region_type', 'metadata', 'collapsed_clusters', 'collapsed_translons',
      'add_translon', 'clusters', 'rank_by', 'anchor_fc', 'view_window', 'frame', 'summary_track', 'kmer'].map(k => [k, val(k)])),
    output_errors: [...document.querySelectorAll('.shiny-output-error:not(.shiny-output-error-validation)')].filter(vis)
      .map(e => (e.id || '?') + ': ' + e.innerText.trim().slice(0, 200)).filter(x => !/: $/.test(x)),
    notifications: [...document.querySelectorAll('.shiny-notification')].map(e => ({ type: (e.className.match(/shiny-notification-(error|warning|message)/) || [, 'default'])[1],
      text: e.innerText.replace(/^\s*×\s*/, '').trim().slice(0, 300) })),
    shiny_errors: window.__mb ? window.__mb.errors.slice() : [],
    renders: window.__mb ? window.__mb.n : 0,
    disabled_during_redraw: window.__mb ? window.__mb.disabled_during_redraw : undefined,
    nav: window.Shiny && Shiny.shinyapp ? Shiny.shinyapp.$inputValues.navbarID : null, hash: location.hash,
    handoff_disabled: (() => { const b = document.getElementById(ns + 'to_metaloci'); return b ? !!b.disabled : null; })(),
    metaloci_text: [...document.querySelectorAll('#metalocus-status, [id^="metalocus-"]')].map(e => e.innerText || '')
      .filter(t => /librar/.test(t)).join(' | ').slice(0, 400),
    disconnected: !!document.querySelector('#shiny-disconnected-overlay') || !(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected()),
  };
}, NS);

// Shiny idle for `quiet` ms (shiny-busy absent), at most `max` ms.
async function idle(page, quiet = 800, max = MAX) {
  const t0 = Date.now(); let q = 0;
  while (Date.now() - t0 < max) {
    const busy = await page.evaluate(() => document.documentElement.classList.contains('shiny-busy') ||
      [...document.querySelectorAll('.recalculating')].some(e => e.offsetParent !== null && /myPlotlyPlot/.test(e.id))).catch(() => true);
    q = busy ? 0 : q + 100;
    if (q >= quiet) return true;
    await page.waitForTimeout(100);
  }
  return false;
}
// Run `act`, then wait until the heatmap output was sent again (if `rerender`) and Shiny is idle.
async function settle(page, act, rerender = true) {
  const n0 = await page.evaluate(() => window.__mb.n);
  await act();
  if (rerender) await page.waitForFunction(n => window.__mb.n > n, n0, { timeout: MAX, polling: 100 })
    .catch(() => { throw new Error('heatmap output was not re-rendered within ' + MAX + ' ms'); });
  if (!(await idle(page))) throw new Error('app still busy after ' + MAX + ' ms');
}

const openSettings = async p => { if (await p.locator('#' + NS + 'floating_settings').isHidden()) await p.locator('#' + NS + 'toggle_settings').click(); };
const closeSettings = async p => { const s = p.locator('#' + NS + 'floating_settings');
  if (await s.isVisible()) await s.locator('.rc-settings-head .btn-close').click(); };
const openView = async p => { const d = p.locator('details.mega-view-advanced'); if (!(await d.evaluate(e => e.open))) await d.locator('> summary').click(); };
const plot = p => settle(p, () => p.locator('#' + NS + 'go').click());
// checkbox in the settings panel (applies on Plot) or in the View options drawer (applies at once)
async function setBox(p, id, on, where = 'view') {
  if (where === 'settings') await openSettings(p); else await openView(p);
  const box = p.locator('#' + NS + id);
  if ((await box.isChecked()) === on) return false;
  await box.setChecked(on);
  return true;
}
// client-side selectize: click the box, click the option with this value
async function pickOption(p, id, value) {
  const sel = '#' + NS + id + ' + .selectize-control';
  await p.locator(sel + ' .selectize-input').click();
  const opt = p.locator(`${sel} .selectize-dropdown .option[data-value="${value}"]`);
  await opt.first().waitFor({ state: 'visible', timeout: 20000 });
  await opt.first().click();
  await p.waitForTimeout(300);
}
// server-side selectize (gene): type, pick the first option containing the text
async function typeOption(p, id, text) {
  const sel = '#' + NS + id + ' + .selectize-control';
  await p.locator(sel + ' .selectize-input').click();
  await p.keyboard.type(text, { delay: 40 });
  const opt = p.locator(sel + ' .selectize-dropdown .option', { hasText: text });
  await opt.first().waitFor({ state: 'visible', timeout: 30000 });
  await opt.first().click();
  await p.keyboard.press('Escape');
  await p.waitForTimeout(300);
}

async function open(p) {
  await p.goto(U + '#MegaBrowser', { timeout: 120000 });
  await p.waitForFunction(ns => window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected() && Shiny.shinyapp.$inputValues[ns + 'tx'], NS, { timeout: 120000 });
  if (!(await idle(p, 1000))) throw new Error('app busy after opening the MegaBrowser');
}
// switch the collection (Settings > Data) and the gene, then wait for the isoform to follow
async function collection(p, dff, gene) {
  await openSettings(p);
  await pickOption(p, 'dff', dff);
  await idle(p, 1000);
  await closeSettings(p);  // the open panel covers the gene drop-down
  await typeOption(p, 'gene', gene);
  await p.waitForFunction(([ns, g]) => String(Shiny.shinyapp.$inputValues[ns + 'gene'] || '').toUpperCase().includes(g) && Shiny.shinyapp.$inputValues[ns + 'tx'], [NS, gene], { timeout: 60000 });
  await idle(p, 1000);
}

// ---- scenarios: [name, async (p, step) => ...]; step(name, fn) records the state after fn ----
const HUMAN = 'all_samples-Homo_sapiens', YEAST = 'all_samples-Saccharomyces_cerevisiae';
const SCENARIOS = {
  // 1. paper Fig. 6C: ATF4 on the human collection, then the "Paper preset (Fig. 6C)" button (ISR score ranking)
  human_6c: async (p, step) => {
    await step('open', () => open(p));
    await step('plot ATF4', () => plot(p));
    await step('paper preset 6C', async () => { await openView(p); await settle(p, () => p.locator('#' + NS + 'fig6c_preset').click()); });
  },
  // 2. collapse clusters on / off (View options), with K-means 5 and 3
  human_clusters: async (p, step) => {
    await step('open', () => open(p));
    await step('plot ATF4', () => plot(p));
    await step('collapse clusters on', () => settle(p, () => setBox(p, 'collapsed_clusters', true)));
    await step('collapse clusters off', () => settle(p, () => setBox(p, 'collapsed_clusters', false)));
    await step('k-means 3 + plot', async () => {
      // ion.rangeSlider: click the handle, arrow keys like a user; its own API if the build has no keyboard support
      const h = p.locator('.shiny-input-container:has(#' + NS + 'clusters) .irs-handle').first();
      await h.click(); for (let i = 0; i < 2; i++) await p.keyboard.press('ArrowLeft');
      const ok = await p.waitForFunction(ns => Shiny.shinyapp.$inputValues[ns + 'clusters'] === 3, NS, { timeout: 3000 }).then(() => true).catch(() => false);
      if (!ok) await p.evaluate(ns => jQuery('#' + ns + 'clusters').data('ionRangeSlider').update({ from: 3 }), NS);
      await p.waitForFunction(ns => Shiny.shinyapp.$inputValues[ns + 'clusters'] === 3, NS, { timeout: 10000 });
      await plot(p);
    });
    await step('collapse clusters on (k = 3)', () => settle(p, () => setBox(p, 'collapsed_clusters', true)));
  },
  // 3. translons on (Settings, applies on Plot), then collapse translons on / off (View options)
  human_translons: async (p, step) => {
    await step('open', () => open(p));
    await step('translons on + plot', async () => { await setBox(p, 'add_translon', true, 'settings'); await closeSettings(p); await plot(p); });
    await step('collapse translons on', () => settle(p, () => setBox(p, 'collapsed_translons', true)));
    await step('collapse translons + clusters', () => settle(p, () => setBox(p, 'collapsed_clusters', true)));
    await step('collapse clusters off', () => settle(p, () => setBox(p, 'collapsed_clusters', false)));
    await step('collapse translons off', () => settle(p, () => setBox(p, 'collapsed_translons', false)));
  },
  // 4. combinations on yeast GCN4 (smaller collection): normalisation, region, ordering, frames, collapse
  yeast_combos: async (p, step) => {
    await step('open', () => open(p));
    await step('yeast GCN4 plot', async () => { await collection(p, YEAST, 'GCN4'); await plot(p); });
    for (const norm of ['cpm', 'zscore', 'region_share', 'none']) {
      await step('normalization ' + norm, async () => { await openSettings(p); await pickOption(p, 'normalization', norm); await closeSettings(p); await plot(p); });
    }
    await step('region cds', async () => { await openSettings(p); await pickOption(p, 'region_type', 'cds'); await closeSettings(p); await plot(p); });
    await step('region mrna + split frames', async () => {
      await openSettings(p); await pickOption(p, 'region_type', 'mrna'); await setBox(p, 'frame', true, 'settings'); await closeSettings(p); await plot(p); });
    await step('collapse clusters (frames)', () => settle(p, () => setBox(p, 'collapsed_clusters', true)));
    await step('order by INHIBITOR only + plot', async () => {
      await setBox(p, 'collapsed_clusters', false);
      await openSettings(p);
      // the "Order libraries by" multi-select: remove every chosen item, then add INHIBITOR
      await p.evaluate(ns => { const s = document.getElementById(ns + 'metadata').selectize; s.clear(); }, NS);
      await pickOption(p, 'metadata', 'INHIBITOR'); await p.keyboard.press('Escape'); await closeSettings(p); await plot(p); });
    await step('summary track + frames off + plot', async () => {
      await setBox(p, 'frame', false, 'settings'); await setBox(p, 'summary_track', true, 'settings'); await closeSettings(p); await plot(p); });
  },
  // 5. human combination: Fig. 6C preset, then collapse clusters / translons on top of the rank view
  human_6c_combo: async (p, step) => {
    await step('open', () => open(p));
    await step('paper preset 6C', async () => { await openView(p); await settle(p, () => p.locator('#' + NS + 'fig6c_preset').click()); });
    await step('preset + collapse clusters', () => settle(p, () => setBox(p, 'collapsed_clusters', true)));
    await step('preset + collapse clusters off', () => settle(p, () => setBox(p, 'collapsed_clusters', false)));
    await step('preset + normalization cpm + plot', async () => { await openSettings(p); await pickOption(p, 'normalization', 'cpm'); await closeSettings(p); await plot(p); });
  },
  // 6. daily QA 2026-12-14 D1: "Meta-loci of this set" clicked during the collapsed-view redraw must either wait
  //    (button disabled until the redraw is rendered) or navigate; never acknowledge without routing
  human_6c_handoff: async (p, step) => {
    const toMeta = async () => {
      const t0 = Date.now();
      // a disabled button (redraw in flight) is clicked again as soon as it is enabled, like an impatient user
      await p.waitForFunction(id => { const b = document.getElementById(id); return b && !b.disabled; }, NS + 'to_metaloci',
                              { timeout: MAX, polling: 50 });
      await p.locator('#' + NS + 'to_metaloci').click();
      await p.waitForFunction(() => Shiny.shinyapp.$inputValues.navbarID === 'metalocus', null, { timeout: 90000, polling: 100 })
        .catch(() => { throw new Error('no navigation to Meta-loci within 90 s of the click (' + (Date.now() - t0) + ' ms)'); });
      await idle(p, 1000);
    };
    const back = async () => { await p.goto(U + '#MegaBrowser'); };
    await step('open', () => open(p));
    await step('paper preset 6C', async () => { await openView(p); await settle(p, () => p.locator('#' + NS + 'fig6c_preset').click()); });
    await step('collapse, Meta-loci at once (redraw in flight)', async () => {
      await setBox(p, 'collapsed_clusters', true);
      await p.waitForTimeout(150);
      const disabled = await p.evaluate(id => document.getElementById(id).disabled, NS + 'to_metaloci');
      await p.evaluate(d => { window.__mb.disabled_during_redraw = d; }, disabled);
      await toMeta();
    });
  },
  // the daily QA's exact steps: app-generated Fig. 6C link, collapse, Copy link and Meta-loci as soon as the header
  // says 3 rows (before the heatmap redraw has settled)
  human_6c_link_handoff: async (p, step) => {
    await step('open the Fig. 6C link', async () => {
      const n0 = 0;
      await p.goto(U + '?level=single_locus&target=megabrowser&locus=ENST00000674920&preset=fig6c_v1&scope=all&collection=all_samples-Homo_sapiens',
                   { timeout: 120000 });
      await p.waitForFunction(ns => window.__mb && window.__mb.n > 0 && /4,5\d\d libraries \| 4,5\d\d rows/.test(
        (document.getElementById(ns + 'display_counts') || {}).innerText || ''), NS, { timeout: MAX, polling: 200 });
      if (!(await idle(p, 1000))) throw new Error('app busy after the link');
    });
    await step('collapse, Copy link + Meta-loci at "3 rows"', async () => {
      await setBox(p, 'collapsed_clusters', true);
      await p.waitForFunction(ns => / 3 rows/.test((document.getElementById(ns + 'display_counts') || {}).innerText || ''), NS,
                              { timeout: MAX, polling: 20 });
      const copy = p.locator('button:visible', { hasText: 'Copy link' }).first();
      if (await copy.count()) await copy.click({ timeout: 5000 }).catch(() => {});
      await p.waitForFunction(id => { const b = document.getElementById(id); return b && !b.disabled; }, NS + 'to_metaloci',
                              { timeout: MAX, polling: 50 });
      await p.locator('#' + NS + 'to_metaloci').click();
      await p.waitForFunction(() => Shiny.shinyapp.$inputValues.navbarID === 'metalocus', null, { timeout: 90000, polling: 100 })
        .catch(() => { throw new Error('no navigation to Meta-loci within 90 s of the click'); });
      await idle(p, 1000);
    });
  },
  // the same handoff twice in one session (back to the Heatmap through the navbar, click again)
  human_6c_handoff_twice: async (p, step) => {
    const go = async () => {
      await p.waitForFunction(id => { const b = document.getElementById(id); return b && !b.disabled; }, NS + 'to_metaloci',
                              { timeout: MAX, polling: 50 });
      await p.locator('#' + NS + 'to_metaloci').click();
      await p.waitForFunction(() => Shiny.shinyapp.$inputValues.navbarID === 'metalocus', null, { timeout: 90000, polling: 100 })
        .catch(() => { throw new Error('no navigation to Meta-loci within 90 s of the click'); });
      await idle(p, 1000);
    };
    await step('open', () => open(p));
    await step('paper preset 6C', async () => { await openView(p); await settle(p, () => p.locator('#' + NS + 'fig6c_preset').click()); });
    await step('collapse, settled', () => settle(p, () => setBox(p, 'collapsed_clusters', true)));
    await step('Meta-loci (first)', go);
    await step('back to the Heatmap', async () => {
      await p.evaluate(() => { const a = document.querySelector('a[data-value="MegaBrowser"]'); if (a) a.click(); });
      await p.waitForFunction(() => Shiny.shinyapp.$inputValues.navbarID === 'MegaBrowser', null, { timeout: 30000, polling: 100 });
      await idle(p, 1000);
    });
    await step('Meta-loci (second, same set)', go);
  },
  human_6c_handoff_settled: async (p, step) => {
    await step('open', () => open(p));
    await step('paper preset 6C', async () => { await openView(p); await settle(p, () => p.locator('#' + NS + 'fig6c_preset').click()); });
    await step('collapse, settled', () => settle(p, () => setBox(p, 'collapsed_clusters', true)));
    await step('Meta-loci after the collapsed render', async () => {
      await p.locator('#' + NS + 'to_metaloci').click();
      await p.waitForFunction(() => Shiny.shinyapp.$inputValues.navbarID === 'metalocus', null, { timeout: 90000, polling: 100 })
        .catch(() => { throw new Error('no navigation to Meta-loci within 90 s'); });
      await idle(p, 1000);
    });
  },
  human_6c_handoff_expanded: async (p, step) => {
    await step('open', () => open(p));
    await step('paper preset 6C', async () => { await openView(p); await settle(p, () => p.locator('#' + NS + 'fig6c_preset').click()); });
    await step('collapse on, then off (expanded)', async () => {
      await settle(p, () => setBox(p, 'collapsed_clusters', true)); await settle(p, () => setBox(p, 'collapsed_clusters', false)); });
    await step('Meta-loci after expanding', async () => {
      await p.locator('#' + NS + 'to_metaloci').click();
      await p.waitForFunction(() => Shiny.shinyapp.$inputValues.navbarID === 'metalocus', null, { timeout: 90000, polling: 100 })
        .catch(() => { throw new Error('no navigation to Meta-loci within 90 s'); });
      await idle(p, 1000);
    });
  },
};

(async () => {
  const browser = await chromium.launch({ args: ['--no-sandbox', '--use-gl=swiftshader', '--enable-unsafe-swiftshader'] });
  const rows = [];
  const flush = () => fs.writeFileSync(OUT, JSON.stringify(rows, null, 1));
  for (const name of WHICH.split(',')) {
    const fn = SCENARIOS[name];
    if (!fn) { rows.push({ scenario: name, step: 'unknown scenario', error: 'no such scenario' }); continue; }
    const page = await browser.newPage({ viewport: { width: 1600, height: 1000 } });
    const js = [];
    page.on('pageerror', e => js.push('pageerror: ' + e.message.split('\n')[0].slice(0, 300)));
    page.on('console', m => { if (m.type() === 'error' && !NOISE.test(m.text())) js.push('console: ' + m.text().split('\n')[0].slice(0, 300)); });
    await page.addInitScript(PROBE);
    let failed = false;
    const step = async (label, act) => {
      if (failed) { rows.push({ scenario: name, step: label, skipped: true }); return; }
      js.length = 0; const t0 = Date.now(); let error = null;
      try { await act(); } catch (e) { error = e.message.split('\n').slice(0, 4).join(' | ').slice(0, 600); failed = true; }
      const row = { scenario: name, step: label, ms: Date.now() - t0, error, js_errors: js.slice(0, 10) };
      row.state = await state(page).catch(e => ({ state_error: e.message }));
      if (error && process.env.RC_E2E_SHOTS) await page.screenshot({ path: `${process.env.RC_E2E_SHOTS}/${name}_${rows.length}.png` }).catch(() => {});
      rows.push(row); flush();
      process.stderr.write(`[e2e] ${name} / ${label}: ${error || 'done'} (${row.ms} ms; ${row.state.counts || ''})\n`);
    };
    try { await fn(page, step); } catch (e) { rows.push({ scenario: name, step: 'driver', error: e.message }); }
    await page.close();
  }
  flush();
  await browser.close();
})().catch(e => { console.error(e); process.exit(2); });
