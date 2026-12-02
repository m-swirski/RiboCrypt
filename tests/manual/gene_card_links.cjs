// Gene card links and the shared gene: #gene_card?gene=ALB and ?level=gene_card&locus=ALB open ALB; the context
// bar chip shows the symbol; the card follows the gene of the page the user was on, and its own box sets the chip.
//   RC_APP_URL=http://127.0.0.1:7799/ node tests/manual/gene_card_links.cjs [desktop|phone] [shots dir]
const { check, idle, tab, open, shot, text, run } = require('./p1_lib.cjs');
const title = page => page.waitForSelector('#gene_card-title .rc-gene-title', { timeout: 60000 }).then(() => text(page, '#gene_card-title .rc-gene-title'));
const chip = page => text(page, '#rc_ctx_gene');
const settle = async (page, want) => { await page.waitForFunction(w => { const e = document.querySelector('#gene_card-title .rc-gene-title');
  return e && e.innerText.trim() === w; }, want, { timeout: 60000 }).catch(() => {}); await idle(page, 1000); };
run(async ctx => {
  for (const url of ['#gene_card?gene=ALB', '?level=gene_card&locus=ALB', '?level=gene_card&locus=ENSG00000163631']) {
    const p = await open(ctx, url, 2000); await settle(p, 'ALB');
    check((await tab(p)) === 'gene_card', `${url}: gene card tab`);
    check((await title(p)).trim() === 'ALB', `${url}: card shows ALB (got ${(await title(p)).trim()})`);
    check((await chip(p)).trim() === 'ALB', `${url}: bar gene chip shows ALB (got "${(await chip(p)).trim()}")`);
    await idle(p, 3000);  // the default gene of the other pages must not come back
    check((await title(p)).trim() === 'ALB', `${url}: still ALB after the other pages started`);
    if (url.startsWith('#')) await shot(p, 'gene_card_ALB');
    await p.close();
  }
  const p = await open(ctx, '#gene_card', 2000); await settle(p, 'ATF4');
  check((await title(p)).trim() === 'ATF4', 'plain #gene_card: default gene ATF4');
  check((await chip(p)).trim() === 'ATF4', `chip shows the symbol, not the gene id (got "${(await chip(p)).trim()}")`);
  // the page's own box (HBB) -> chip
  await p.evaluate(() => Shiny.setInputValue('gene_card-gene', 'ENSG00000244734')); await settle(p, 'HBB');
  check((await title(p)).trim() === 'HBB' && (await chip(p)).trim() === 'HBB', `own gene box: card and chip show HBB (chip "${(await chip(p)).trim()}")`);
  // another gene page: the chip shows that page's gene, and the card follows it
  await p.evaluate(() => document.querySelector('#navbarID a[data-value="MegaBrowser"]').click()); await idle(p, 2500);
  const g = (await chip(p)).trim();
  check(g.length > 0 && !/^ENS/.test(g), `Heatmap page: chip shows its gene (${g})`);
  await p.evaluate(() => document.querySelector('#navbarID a[data-value="gene_card"]').click()); await settle(p, g);
  check((await title(p)).trim() === g, `back on the card: it follows the shared gene (${g}; card ${(await title(p)).trim()})`);
  await p.close();
});
