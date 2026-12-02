// P1 feature checks: Selection report link in the context bar, Download menus (gene card, codon atlas),
// study card "Open in Heatmap", showcase cards (ALB gene card; stop-codon wording).
//   RC_APP_URL=http://127.0.0.1:7799/ node tests/manual/features_p1.cjs [desktop|phone] [shots dir]
const { check, idle, tab, open, shot, text, run } = require('./p1_lib.cjs');
// close the open modal with its own button (Escape is ignored while the modal still fades in)
const closeModal = async p => {
  await p.waitForTimeout(700);
  const btn = p.locator('.modal.show [data-bs-dismiss="modal"], .modal.show [data-dismiss="modal"]').last();
  if (await btn.count()) await btn.click().catch(() => p.keyboard.press('Escape')); else await p.keyboard.press('Escape');
  await p.waitForSelector('.modal', { state: 'detached', timeout: 15000 }).catch(() => {});
  await p.waitForSelector('.modal-backdrop', { state: 'detached', timeout: 15000 }).catch(() => {}); await p.waitForTimeout(400);
};
run(async ctx => {
  // --- context bar: Report on a page that is not Select
  let p = await open(ctx, '?level=codon_atlas', 2500);
  await p.waitForSelector('#codon_atlas-title', { timeout: 60000 });
  const report = p.locator('#subset_report-open');
  check(await report.isVisible(), 'codon atlas: Selection report link is in the context bar');
  check((await p.locator('.rc-report-row').count()) === 0, 'no report button row left in a page');
  await report.click(); await p.waitForSelector('.modal.show', { timeout: 30000 }); await idle(p, 800);
  check(/Selection report|librar/i.test(await text(p, '.modal.show')), 'the report opens as a modal');
  await shot(p, 'report_modal'); await closeModal(p);
  // --- codon atlas Download menu
  await p.locator('#codon_atlas-export-menu').click();
  check(await p.locator('#codon_atlas-export-csv').isVisible(), 'codon atlas: Download menu opens (CSV item)');
  await shot(p, 'codon_download_menu');
  await p.locator('#codon_atlas-export-methods').click(); await p.waitForSelector('.modal.show textarea', { timeout: 30000 });
  const m1 = await p.inputValue('.modal.show textarea');
  check(/relative codon dwell at the ribosome A site/i.test(m1) && /log2 relative dwell/.test(m1), `codon atlas methods text names what is plotted and the unit ("${m1.slice(-220)}")`);
  await closeModal(p); await p.close();
  // --- gene card Download menu
  p = await open(ctx, '?level=gene_card&locus=ALB', 2500);
  await p.waitForSelector('#gene_card-title .rc-gene-title', { timeout: 60000 }); await idle(p, 1500);
  await p.locator('#gene_card-export-menu').click();
  check(await p.locator('#gene_card-export-png').isVisible(), 'gene card: Download menu opens (PNG item)');
  await p.locator('#gene_card-export-methods').click(); await p.waitForSelector('.modal.show textarea', { timeout: 30000 });
  const m2 = await p.inputValue('.modal.show textarea');
  check(/ALB/.test(m2) && /CPM/.test(m2), `gene card methods text names the gene and the unit ("${m2.slice(0, 90)}...")`);
  await shot(p, 'gene_methods'); await closeModal(p);
  const dl = p.waitForEvent('download', { timeout: 30000 }).catch(() => null);
  await p.locator('#gene_card-export-menu').click(); await p.locator('#gene_card-export-csv').click();
  const file = await dl;
  check(!!file && /ribocrypt_gene_ALB\.csv/.test(file.suggestedFilename()), `gene card CSV downloads (${file ? file.suggestedFilename() : 'none'})`);
  const jumps = await text(p, '#gene_card-jumps');
  check(/Tracks/.test(jumps) && /Heatmap/.test(jumps) && !/MegaBrowser|Browser/.test(jumps), `gene card jump buttons: ${jumps.replace(/\s+/g, ' ').trim()}`);
  await p.close();
  // --- study card: Open in Heatmap
  p = await open(ctx, '?level=data&study=PRJNA238879', 2500);
  await p.waitForSelector('.rc-study-card', { timeout: 60000 }); await idle(p, 1500);
  const hm = p.locator('.rc-study-card button', { hasText: 'Open in Heatmap' });
  check(await hm.isVisible(), 'study card has "Open in Heatmap"');
  await shot(p, 'study_card');
  await hm.click();
  await p.waitForFunction(() => /level=single_locus/.test(location.search) || (window.Shiny && Shiny.shinyapp.$inputValues.navbarID === 'MegaBrowser'), null, { timeout: 30000 }).catch(() => {});
  await idle(p, 2500); await p.waitForTimeout(6000);
  check((await tab(p)) === 'MegaBrowser', `Open in Heatmap lands on the Heatmap page (${await tab(p)})`);
  const bar = (await text(p, '#rc_ctx_selection')).replace(/\s+/g, ' ');
  check(/arsenite|WT|PRJNA238879/.test(bar), `the study is the selection in the bar ("${bar.slice(0, 120)}")`);
  await shot(p, 'study_heatmap'); await p.close();
  // --- showcase
  p = await open(ctx, '#showcase', 2500);
  await p.waitForSelector('#showcase-alb_liver', { timeout: 60000 });
  const stop = await text(p, '#showcase-stop_codon');
  check(/not pre-treated with an elongation inhibitor/.test(stop) && /Ingolia et al\. 2011 \(Fig\. 1D\)/.test(stop), 'stop-codon card: claim and figure of the cited paper');
  await shot(p, 'showcase', true);
  await p.locator('#showcase-alb_liver a.rc-show-open').click();
  await p.waitForSelector('#gene_card-title .rc-gene-title', { timeout: 60000 }); await idle(p, 2000);
  check((await text(p, '#gene_card-title .rc-gene-title')).trim() === 'ALB', 'ALB card opens the gene card on ALB in one click');
  await p.waitForFunction(() => /liver/.test((document.querySelector('#gene_card-tiles') || {}).innerText || ''), null, { timeout: 30000 }).catch(() => {});
  check(/liver \| (HepG2|Huh7)/.test(await text(p, '#gene_card-tiles')), 'ALB: highest group is a liver cell line (the claim is visible)');
  await p.close();
});
