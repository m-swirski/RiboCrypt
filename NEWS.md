# RiboCrypt 1.15.6 (app v2, unreleased)

## Select -> one of three levels (paper Fig. 2B)

* Navbar: Home, **Select (Observatory)**, **Single locus** (Browser, MegaBrowser, Ortholog), **Meta-loci**
  (collection meta-loci, Motif metaplot), **Global / differential** (library metrics, Differential expression,
  Translation, Codon dwell time), Translons, **QC / metadata** (Samples, Studies, SRA search, UMAP, Frame bias,
  FastQ report), Tutorial. Tab values are unchanged (`#browser`, `#MegaBrowser`, `#Observatory`, ...), so old
  URLs and bookmarks keep working; new tabs are `#metalocus`, `#global`, `#ortholog`.
* Subset builder in the Observatory (`rc_subset`: metadata split / classes, UMAP and table selections, megabrowser
  clusters, pasted or uploaded Run lists, saved JSON) and a level chooser (also without a subset = all libraries).
  All levels receive the same subset; subsets come back from the levels (Global lasso, megabrowser clusters).
* `rc_view_request` navigation: megabrowser library click -> track browser; "Meta-loci of this set" -> Meta-loci;
  meta-loci row click -> the locus in the megabrowser with the same subset. Requests are URL-serialisable
  (`?level=...`); old megabrowser links with `motif=` open Meta-loci.
* Single locus: megabrowser restricted to and grouped by the subset (group means, CDS share panel, frame share,
  colour relative to a reference group, "Paper preset (Fig. 2D)": 12-nt bins, leader + CDS, >= 100 P-sites,
  share of region, cap at the 98th percentile of |log2|). The motif select left the megabrowser.
  Ortholog view (cross-species aligned codon axis, Fig. 2E; needs Suggests `pwalign`).
* Meta-loci: stored motif tables, annotation classes (CDS, translon classes), codon sets and uploaded regions;
  per-library heatmap, groups side by side with a difference track (pooled or within study), merged frame
  profile, loci as rows; peak score per library is sent to Global.
* Global / differential: library metrics (pause scores, region ratios, gene-set scores) as scatter with lasso,
  metric / gene-level / codon dwell comparison between two groups.
* Precomputed collection products (massiveNGSpipe collection product registry) are read from
  `<collection>/app_products/` first and from the options `RiboCrypt.library_metrics`, `RiboCrypt.dwell_store`,
  `RiboCrypt.ortholog_table` second; a missing product shows how to build it.
* Optional runtime track provider behind the experimental unlock (`RiboCrypt.track_provider`, feature
  `track_ext1`); the `RiboCrypt.explorer` option gate is removed.

## Megabrowser normalisation (bug fix; changes the "tpm" mode's output)

* "tpm" divided each position by another library's size (size vector recycled down the rows, since
  2026-02-15). The mode is now **CPM by library size**: each library is divided by its own size, looked up by Run
  (no positional matching; missing, NA or zero sizes stop with the Runs named). Library size = gene-level mRNA
  P-site total, all mappers (`QC_STATS/libSizes_gene_mrna.rds`), else the Run-keyed `totalCounts_mrna.rds`.
* Modes: Max per library (default, unchanged), Share of displayed region, CPM by library size, Z-score per
  library (no log step any more, diverging colour scale; fixes NaN / kmeans errors), Raw counts (new).
  Old values `maxNormalized`, `transcriptNormalized`, `tpm` are accepted as aliases; "Other gene tpm bins" is now
  "Other gene expression bins" (old name accepted).
* "Sort by other gene" ranks libraries by the other gene's CPM (gene total / library size).

# RiboCrypt (development, unreleased)

## Mappability shading and unique + all mappers (both off by default)

* Browser setting "Shade low-mappability regions" (Settings tab; `options(RiboCrypt.mappability_shading = TRUE)`
  for default on; `multiOmicsPlot_ORFikExp(mappability_shading = TRUE)`): light grey rectangles behind the
  coverage tracks where fewer than 50% of the 28-mer P-site positions are uniquely mappable
  (`RiboCrypt.mappability_shading_threshold`). Source: the species mappability store (exact track, then
  <=2 mismatches; `RiboCrypt.mappability_shading_track`), else `mapability/28mers_mappability.bw` read for the
  viewed window only; species without either get no shading.
* Browser switch "Unique + all mappers" (Browser tab, under "Unique alignments"; URL `dual_mappers=TRUE`;
  `multiOmicsPlot_ORFikExp(reads_all = )`): unique mappers drawn as usual (frame colours), all mappers as a
  light grey area behind them in the same track. The y axis stays scaled to the unique mappers (repeat sinks
  run into the top; hover shows the all-mapper value); `options(RiboCrypt.dual_mapper_y = "all")` scales to
  all mappers. Regular browser only (collections in the observatory have no unique-mapper tracks).

# RiboCrypt 1.15.5

## Experimental feature unlock (`experimental_feature_password`)

* New argument `RiboCrypt_app(experimental_unlock = NULL)`: a shared unlock code for
  private / experimental features. No user accounts: collaborators type the code in
  the masked "Experimental features (code)" box in the browser or observatory
  settings, and the features unlock for their own browser session only (a reload
  locks again; nothing is stored in URLs, bookmarks or cookies).
* The code can also come from `options(RiboCrypt.experimental_unlock_file = path)`
  (recommended, together with `experimental_unlock_file(path)`; file mode 600),
  `options(RiboCrypt.experimental_unlock = value)` or the environment variables
  `RIBOCRYPT_EXPERIMENTAL_UNLOCK_FILE` / `RIBOCRYPT_EXPERIMENTAL_UNLOCK`.
  Only a salted HMAC-SHA256 of the code is kept in memory; plain option and
  environment values are cleared after reading. The code never reaches the client
  (HTML, outputs, share URLs, cache keys or error messages).
* Wrong codes are rate limited (2 s cool-down, at most 5 wrong codes per minute per
  session, 50 per minute per process). Feedback is only "Unlocked" / "Wrong code".
* Generic gate for later features: `experimental_feature_enabled(session, "<feature>")`.

## Behaviour change: explainability mode needs the unlock

* The explainability ("expectancy") mode is now an experimental feature. The
  explain store option (`RiboCrypt.explain_store` / `RIBOCRYPT_EXPLAIN_STORE`) alone
  is no longer enough: the explain settings (status, expected E, pLDDT, UniProt,
  translon and Paralloc lanes) are rendered and computed only for sessions unlocked
  with the code. Without `experimental_unlock` configured (default) the mode stays
  hidden, also for local use; for local testing pass any value and type it in.
* `explain_mode=TRUE` in a shared URL is ignored for locked sessions and is only
  written to share URLs from unlocked sessions.
