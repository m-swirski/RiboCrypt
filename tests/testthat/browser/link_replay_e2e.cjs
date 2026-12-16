// Browser driver of tests/testthat/test_e2e_link_replay.R (link audit 2026-12-16): each scenario builds a view in the
// UI like a user, records its state and a result signature, clicks the page's Copy link button, then opens the copied
// link in a NEW browser context (fresh profile: no cookies, no local storage, a new Shiny session) and records the same
// state there. node link_replay_e2e.cjs <app url> <out.json> <scenario[,scenario...]>
// Rows: {scenario, phase: "generate" | "replay", link, url, ms, error, state}. This file never asserts.
const fs = require('fs');
const path = require('path');
const { chromium } = require('@playwright/test');
const [U0, OUT, WHICH] = process.argv.slice(2);
const U = U0.replace(/\/?$/, '/');
const MAX = +(process.env.RC_E2E_STEP_MS || 240000);
const SHOTS = process.env.RC_E2E_SHOTS || null;
const NOISE = /favicon|Failed to load resource|viewBox|GPU stall|WebGL|swiftshader/i;
// public 16-library ATF4 fixture of the audit (DMSO / Thaps, PRJNA727298)
const HV = 'eJyrVipTsjLUUSpWsqpWSs7PyUksKE5NiU_OKS0uSS0CipYUlabW1gIA_tEN_A';
const SUBSET = 'eJxV0EHPgjAMBuC_YuqVg4MJ-zx_MV6MBr0ZDsM1SgLUrGBiDP_dTQ_a256-zdb1CXf03FAPq5OqEiB_sX3DXSBsqKMZ21uDPUPIOnK2bYZHzMr1PpZaW2Mbvbc8oJvxWDMOMWEa_RljxPaOLpbIO_Sx8r897CCB49Xe3hdfPI3htHp-ktBxKEuldarMIguNX2mhpVAuVAgZob9fqUUc4TPL78tKia5UKBPSQkuhXKgQMlBNCZypDbsS35-ntjAuF4PNsc5NpqGaphdgoXOl';

const PROBE = () => {
  window.__rc = { errors: [], values: {} };
  const hook = () => {
    if (!window.jQuery) return setTimeout(hook, 20);
    jQuery(document)
      .on('shiny:value', e => { window.__rc.values[e.name] = (window.__rc.values[e.name] || 0) + 1; })
      .on('shiny:error', e => { const m = e.error && e.error.message; if (m) window.__rc.errors.push(e.name + ': ' + String(m).slice(0, 300)); });
  };
  hook();
};

async function idle(page, quiet = 1200, max = MAX) {
  const t0 = Date.now(); let q = 0;
  while (Date.now() - t0 < max) {
    // Shiny busy only: some outputs of other pages can stay greyed (.recalculating) while hidden
    const busy = await page.evaluate(() => document.documentElement.classList.contains('shiny-busy')).catch(() => true);
    q = busy ? 0 : q + 150;
    if (q >= quiet) return true;
    await page.waitForTimeout(150);
  }
  return false;
}
const waitFor = (page, fn, arg, ms = MAX) => page.waitForFunction(fn, arg, { timeout: ms, polling: 250 });
const text = (page, sel) => page.evaluate(s => { const e = document.querySelector(s); return e ? e.innerText.trim() : null; }, sel);
// Input values of the session (Shiny keys may carry a ":type" suffix)
const inputs = (page, ids) => page.evaluate(ids => {
  const v = window.Shiny && Shiny.shinyapp ? Shiny.shinyapp.$inputValues : {};
  const o = {};
  ids.forEach(id => { const k = Object.keys(v).find(x => x === id || x.startsWith(id + ':')); o[id] = k === undefined ? null : v[k]; });
  return o;
}, ids);
const common = page => page.evaluate(() => ({
  notifications: [...document.querySelectorAll('.shiny-notification')].map(e => ({
    type: (e.className.match(/shiny-notification-(error|warning|message)/) || [, 'default'])[1],
    text: e.innerText.replace(/^\s*×\s*/, '').trim().slice(0, 300) })),
  shiny_errors: window.__rc ? window.__rc.errors.slice() : [],
  output_errors: [...document.querySelectorAll('.shiny-output-error:not(.shiny-output-error-validation)')]
    .filter(e => e.offsetParent !== null).map(e => (e.id || '?') + ': ' + e.innerText.trim().slice(0, 200)).filter(x => !/: $/.test(x)),
  nav: window.Shiny && Shiny.shinyapp ? Shiny.shinyapp.$inputValues.navbarID : null,
  disconnected: !!document.querySelector('#shiny-disconnected-overlay') || !(window.Shiny && Shiny.shinyapp && Shiny.shinyapp.isConnected()),
  address: location.href,
}));
async function copyLink(page, share) {
  await page.evaluate(id => { const b = document.getElementById(id + '-copy'); if (b) b.scrollIntoView(); }, share);
  await page.locator('#' + share + '-copy').click();
  await waitFor(page, id => { const e = document.querySelector('#' + id + '-link input'); return e && e.value; }, share, 20000);
  return page.evaluate(id => document.querySelector('#' + id + '-link input').value, share);
}
async function shot(page, name) {
  if (!SHOTS) return null;
  const f = path.join(SHOTS, name + '.png');
  await page.screenshot({ path: f, fullPage: false }).catch(() => null);
  return f;
}

// ---------------------------------------------------------------------------------------------------- scenarios
const MB = 'browser_allsamp-';
const heatmapCounts = p => text(p, '#' + MB + 'display_counts');
async function heatmapWait(page, before) {
  await waitFor(page, ([id, b]) => { const e = document.getElementById(id); const t = e ? e.innerText : '';
    return /positions|regions/.test(t) && t !== b; }, [MB + 'display_counts', before || '']);
  await idle(page);
}
const heatmapState = async page => ({ counts: await heatmapCounts(page),
  inputs: await inputs(page, [MB + 'tx', MB + 'viewMode', MB + 'collapsed_introns', MB + 'collapsed_introns_width', MB + 'collapsed_clusters']) });

const S = {
  heatmap_genomic: {
    share: 'share_single_locus',
    async generate(page) {
      // the audit's public fixture link (16 libraries, DMSO / Thaps, collapsed clusters: 2 rows)
      await page.goto(U + `?level=single_locus&target=megabrowser&locus=ENST00000674920&hv=${HV}&subset=${SUBSET}&collection=all_samples-Homo_sapiens`, { timeout: MAX });
      await heatmapWait(page);
      const plain = await heatmapState(page);
      // the switches of the locus toolbar, like a user, then Update plot
      // prettySwitch: the input is the (transparent) click target of the switch
      for (const id of ['viewMode', 'collapsed_introns'])
        await page.evaluate(i => { const e = document.getElementById(i); if (!e.checked) e.click(); }, MB + id);
      await waitFor(page, ids => ids.every(id => Shiny.shinyapp.$inputValues[id] === true), [MB + 'viewMode', MB + 'collapsed_introns'], 15000);
      const before = await heatmapCounts(page);
      await page.locator('#' + MB + 'go').click();
      await heatmapWait(page, before);
      return { plain, ...(await heatmapState(page)) };
    },
    async replay(page) { await heatmapWait(page); return heatmapState(page); },
  },
  metaloci_side: {
    share: 'share_meta_loci',
    async generate(page) {
      const g = await S.heatmap_genomic.generate(page);
      await page.locator('#' + MB + 'to_metaloci').click();
      await waitFor(page, () => Shiny.shinyapp.$inputValues.navbarID === 'metalocus');
      await waitFor(page, () => /librar/.test((document.querySelector('.rc-metaloci-summary') || {}).innerText || ''));
      await idle(page);
      await page.locator('a[data-value="Groups side by side"]').click();
      // window -90..120 on the slider widget itself, normalisation z-score from the Advanced drawer
      await page.evaluate(() => $('#metalocus-window').data('ionRangeSlider').update({ from: -90, to: 120 }));
      await page.locator('.rc-metaloci-adv > summary').click();
      await page.locator('input[name="metalocus-normalise"][value="z"]').check();
      await waitFor(page, () => Shiny.shinyapp.$inputValues['metalocus-normalise'] === 'z');
      await idle(page);
      return { heatmap: g, ...(await S.metaloci_side.state(page)) };
    },
    async state(page) {
      return { summary: await text(page, '.rc-metaloci-summary'),
        inputs: await inputs(page, ['metalocus-tabs', 'metalocus-window', 'metalocus-normalise', 'metalocus-motif', 'metalocus-group_a', 'metalocus-group_b']),
        overlay_traces: await page.evaluate(() => { const g = document.getElementById('metalocus-overlay'); return g && g.data ? g.data.length : null; }) };
    },
    async replay(page) {
      await waitFor(page, () => /librar/.test((document.querySelector('.rc-metaloci-summary') || {}).innerText || ''));
      await idle(page, 2500);
      return S.metaloci_side.state(page);
    },
  },
  translons_search: {
    share: 'share_translons',
    async generate(page) {
      await page.goto(U + '?level=translons&organism=Homo%20sapiens&scope=all&collection=all_samples-Homo_sapiens', { timeout: MAX });
      await S.translons_search.tableWait(page);
      const full = await S.translons_search.state(page);
      const box = page.locator('#predicted_translons-translon_table .dataTables_filter input');
      await box.fill('ATF4');
      await waitFor(page, () => /\(of /.test((document.querySelector('#predicted_translons-translon_table .dataTables_info') || {}).innerText || ''));
      await idle(page);
      // sort by a visible numeric-looking column header (the 4th), descending: two clicks
      const th = page.locator('#predicted_translons-translon_table thead tr:first-child th:visible').nth(3);
      await th.click(); await idle(page); await th.click(); await idle(page);
      return { full, ...(await S.translons_search.state(page)) };
    },
    async tableWait(page) {
      await waitFor(page, () => /of\s+[0-9,]+/.test((document.querySelector('#predicted_translons-translon_table .dataTables_info') || {}).innerText || ''));
      await idle(page);
    },
    async state(page) {
      return { info: await text(page, '#predicted_translons-translon_table .dataTables_info'),
        search_box: await page.evaluate(() => { const e = document.querySelector('#predicted_translons-translon_table .dataTables_filter input'); return e ? e.value : null; }),
        order: await page.evaluate(() => { try { return $('#predicted_translons-translon_table table.dataTable').DataTable().order(); } catch (e) { return null; } }),
        sorted_header: await page.evaluate(() => { const h = document.querySelector('#predicted_translons-translon_table thead th.sorting_desc, #predicted_translons-translon_table thead th.sorting_asc');
          return h ? h.innerText.trim() + ' ' + (h.classList.contains('sorting_desc') ? 'desc' : 'asc') : null; }),
        first_ids: await page.evaluate(() => [...document.querySelectorAll('#predicted_translons-translon_table tbody tr')].slice(0, 7).map(r => r.innerText.split('\t').slice(0, 3).join('|'))),
        inputs: await inputs(page, ['predicted_translons-dff', 'predicted_translons-view']) };
    },
    async replay(page) {
      await S.translons_search.tableWait(page);
      await waitFor(page, () => /\(of /.test((document.querySelector('#predicted_translons-translon_table .dataTables_info') || {}).innerText || ''), null, 90000).catch(() => null);
      await idle(page, 2500);
      return S.translons_search.state(page);
    },
  },
  ortholog_empty: {
    share: 'share_ortholog',
    async generate(page) {
      await page.goto(U + '?level=single_locus&target=ortholog&locus=ENSG00000100219', { timeout: MAX });
      await S.ortholog_empty.plotWait(page);
      const before = await S.ortholog_empty.state(page);
      await page.locator('#ortholog-clear_targets').click();
      await waitFor(page, () => !(Shiny.shinyapp.$inputValues['ortholog-targets'] || []).length, null, 15000);
      const n0 = await page.evaluate(() => window.__rc.values['ortholog-plot'] || 0);
      await page.locator('#ortholog-go').click();
      await waitFor(page, n => (window.__rc.values['ortholog-plot'] || 0) > n, n0);
      await idle(page);
      return { before, ...(await S.ortholog_empty.state(page)) };
    },
    async plotWait(page) {
      await waitFor(page, () => { const g = document.getElementById('ortholog-plot'); return g && g.data && g.data.length; });
      await idle(page, 2000);
    },
    async state(page) {
      return { inputs: await inputs(page, ['ortholog-ref_organism', 'ortholog-gene', 'ortholog-ref_tx', 'ortholog-targets']),
        species_in_plot: await page.evaluate(() => { const g = document.getElementById('ortholog-plot'); if (!g || !g.layout) return null;
          const t = []; Object.keys(g.layout).filter(k => /^yaxis/.test(k)).forEach(k => { const a = g.layout[k]; if (a && a.title) t.push(typeof a.title === 'string' ? a.title : a.title.text); });
          (g.layout.annotations || []).forEach(a => t.push(a.text)); return t.filter(Boolean).join(' | ').slice(0, 1500); }),
        summary_rows: await page.evaluate(() => document.querySelectorAll('#ortholog-summary tbody tr').length) };
    },
    async replay(page) { await S.ortholog_empty.plotWait(page); return S.ortholog_empty.state(page); },
  },
  census_mouse: {
    share: 'census-share',
    async generate(page) {
      await page.goto(U + '#census', { timeout: MAX });
      await waitFor(page, () => document.querySelectorAll('#census-species option').length > 1);
      await idle(page);
      await page.selectOption('#census-species', 'Mus musculus');
      await waitFor(page, () => /librar/.test((document.querySelector('#census-species_note') || {}).innerText || '') &&
        Shiny.shinyapp.$inputValues['census-species'] === 'Mus musculus');
      await page.selectOption('#census-by', 'FRACTION');
      await idle(page, 2000);
      return S.census_mouse.state(page);
    },
    async state(page) {
      return { inputs: await inputs(page, ['census-species', 'census-by']), note: await text(page, '#census-species_note'),
        label_title: await text(page, '#census-label_title') };
    },
    async replay(page) {
      await waitFor(page, () => /librar/.test((document.querySelector('#census-species_note') || {}).innerText || ''));
      await idle(page, 2500);
      return S.census_mouse.state(page);
    },
  },
  study_dialog: {
    share: 'rc_row_share',  // the row dialog's Copy study link (the study card has its own: study_info-card-share)
    async generate(page) {
      await page.goto(U + '#Studies', { timeout: MAX });
      await waitFor(page, () => document.querySelectorAll('#study_info-metadata tbody tr').length > 1);
      await page.locator('#study_info-metadata .dataTables_filter input').fill('PRJNA727298');
      await waitFor(page, () => document.querySelectorAll('#study_info-metadata tbody tr').length <= 3);
      await page.locator('#study_info-metadata tbody tr').first().click();
      await S.study_dialog.cardWait(page);
      await waitFor(page, () => !!document.getElementById('rc_row_share-copy'), null, 30000);
      return Object.assign(await S.study_dialog.state(page),
        { dialog: await text(page, '.modal-dialog .modal-title') });
    },
    async cardWait(page) {
      await waitFor(page, () => /librar/.test((document.querySelector('#study_info-card-study_card') || {}).innerText || ''));
      await idle(page);
    },
    async state(page) {
      return { title: await text(page, '#study_info-card-study_card h3'),
        organism: await text(page, '#study_info-card-study_card .rc-study-meta em'),
        libraries: await page.evaluate(() => { const c = [...document.querySelectorAll('#study_info-card-study_card .rc-chip')].map(e => e.innerText).find(t => /librar/.test(t)); return c || null; }) };
    },
    async replay(page) { await S.study_dialog.cardWait(page); return S.study_dialog.state(page); },
  },
};

(async () => {
  const browser = await chromium.launch();
  const rows = [];
  const fresh = async () => {
    const ctx = await browser.newContext({ viewport: { width: 1500, height: 1000 } });
    await ctx.addInitScript(PROBE);
    const page = await ctx.newPage();
    const js = [];
    page.on('pageerror', e => js.push('pageerror: ' + String(e).slice(0, 300)));
    page.on('console', m => { if (m.type() === 'error' && !NOISE.test(m.text())) js.push('console: ' + m.text().slice(0, 300)); });
    return { ctx, page, js };
  };
  for (const name of WHICH.split(',')) {
    const sc = S[name];
    let link = null;
    for (const phase of ['generate', 'replay']) {
      if (phase === 'replay' && !link) { rows.push({ scenario: name, phase, skipped: true }); continue; }
      const { ctx, page, js } = await fresh();
      const t0 = Date.now(); const row = { scenario: name, phase };
      try {
        if (phase === 'replay') await page.goto(link, { timeout: MAX });
        row.state = await sc[phase](page);
        if (phase === 'generate') { link = await copyLink(page, sc.share); row.link = link; await idle(page, 500); }
        Object.assign(row.state, await common(page));
      } catch (e) {
        row.error = String(e).slice(0, 800);
        try { row.state = Object.assign(row.state || {}, await common(page)); } catch (e2) {}
      }
      row.js_errors = js; row.ms = Date.now() - t0;
      row.shot = await shot(page, `${name}_${phase}`);
      rows.push(row);
      fs.writeFileSync(OUT, JSON.stringify(rows, null, 1));
      await ctx.close();
    }
  }
  await browser.close();
  fs.writeFileSync(OUT, JSON.stringify(rows, null, 1));
})();
