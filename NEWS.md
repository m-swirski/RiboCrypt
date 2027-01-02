# RiboCrypt (unreleased)

* Share links hold large selections: above 1,000 characters the libraries travel in a compact form (sorted run accessions),
  about 4 times shorter. All human libraries but 10 (6,817) take about 4,400 characters; the limit is now 7,000 (was
  4,000). The link names the runs themselves, so it does not expire and cannot open other libraries after a new release;
  runs that are no longer in the collection are named in a notice. Old links keep working.
* Optional link store for selections that still do not fit: `options(RiboCrypt.link_store = "<existing folder>")` (off by
  default), `RiboCrypt.link_store_days` (365, counted from the last opening) and `RiboCrypt.link_store_max_files` (5000).
  Without it such a link carries the fingerprint and the copier is warned, as before.
* Fix: text inside a link that is a file path or a web address is no longer opened by the JSON reader, and a link that
  expands or nests hugely is refused (one of 1,400 characters could keep the app busy for 6 minutes).
* A cut-off link says that its selection is damaged; a link without a collection opens the one of its species.

* Fix (QC > Read lengths): the copied link carries the active selection (libraries and groups, encoded as in the
  Collection tab), and the reads (all / unique mappers) and quality filter next to metric, grouping and sort. Before, a
  link of 429 libraries reopened as the whole collection.
* Fix (Select): a highlight made on the map while the page still starts is kept and reaches the group panel; before it
  was dropped without notice. "New group" pressed in that time waits until the last selection is restored and then adds
  one group from the highlighted libraries; the restored groups stay as they are.

* Fix (Global): leader:CDS, trailer:CDS and CDS totals of a library are looked up by Run id only. Before, a totals file
  without all Run ids but with the same number of libraries was matched by position, which could give a library the
  values of another one without notice. Now a missing Run is named in a warning and set to NA, and a file with no or
  duplicated Run ids gives a warning and no region metrics. The collection count table also has to carry unique Run ids.

# RiboCrypt 1.15.9

* Fix (Data > Studies): the row of a disome (or other) experiment no longer selects the Ribo-seq (monosome) libraries of
  the same study. When its own libraries are not in the sample table of the app, "Select this study" is disabled and the
  dialog gives the reason. The dialog title names the library type. The table search finds a study by any of its ids
  (GEO, BioProject, SRA).
* Fix (Select > Library table): header, filter boxes and cells share one column plan made from the whole table, so widths
  no longer change with sorting or paging, and the filter boxes of the pinned columns stay under their headers.
* Fix (Select > Library table): clearing a filter resets box, slider, rows and the highlighted count together, and the
  clear icon is no longer covered by the slider. A group made from a filter is named after the filtered column.
* Fix (Global > Differential): the copied link of a live contrast restores the two groups, the within-study choice, the
  plot and the measures ('Update plot' still starts the computation), and its status no longer stays on "Reading the new
  contrast...". The page says "no model" when a group has no replicate.

* Fix: a link to an experiment of a species without a collection (e.g. `?dff=all_merged-Wolbachia_pipientis`) opened
  correctly and then changed to the default human gene, when the Select page had loaded its default collection in the
  background. That late default no longer changes the species; choosing another collection in Select still does.

# RiboCrypt 1.15.8 (app v2 phase 2, unreleased)

## Tables: filter boxes, horizontal scroll, pinned columns (2026-12-29)

* Select > Library table: typing in a filter box could end the session ("DataTables warning ... Ajax error" on the next
  request). Unfinished or unsupported text in a number filter (`>=3`, or the first keystrokes of `3 ... 117`) now filters
  nothing, and text that is not a valid regular expression (`HEK293 (`) is searched literally.
* All tables: opening a number or factor column filter keeps the horizontal position (it jumped to the left end), and the
  body follows when the keyboard moves the header.
* Pinned columns are opaque on striped, hovered and selected rows.

## Async heatmap daemons: memory options (2026-12-24, load-time work)

* After a task a daemon runs a full `gc()` only when its RSS is above `RiboCrypt.async_gc_above_gb` (default 2 GB,
  never above `RiboCrypt.async_max_rss_gb`): saves ~1 s per heatmap result, idle daemons may keep up to ~2 GB of garbage.
* A new daemon grows its vector heap once at start (`RiboCrypt.async_worker_heap_mb`, default 1500, 0 = off; a failed
  allocation is ignored): first table in a fresh daemon 8.9 -> 3.6 s.
* Long loci (> `RiboCrypt.collection_block_min_cells`, default 1e8 cells, no interval subset) are read, filtered and
  binned in blocks of `RiboCrypt.collection_block_columns` (512) libraries: same table, no full positions x libraries read.

## Collection reads: no redundant full-table copy (2026-12-23)

* `load_collection_read()`: wide reads (> 3,000 libraries) read every column and subset with `[, ..columns]`, a full
  copy even when the request is all columns in file order (20-25% of a warm one-gene read: ATF4 x 6,827 libraries
  0.11 s + 0.03 s, TTN 6.8 s + 1.7 s). The copy is now skipped in that case; output is unchanged.

## Data > Genomes: standardized genome metadata and GO support (2026-12-18)

* New stored table `<ref>/genome_metadata/genome_metadata.csv` (R/genome_metadata.R, built by
  `inst/scripts/build_genome_metadata.R`): per reference folder the assembly accession with version (GCA_ / GCF_) and
  name of the genome actually used, the GenBank / RefSeq twin (NCBI Assembly), annotation source + release + file +
  date, taxonomy and links (NCBI Assembly, ENA, Ensembl / Ensembl Genomes / NCBI FTP). The accession comes from the
  annotation file the experiments use (genome-build-accession header), add_custom_genome() records or biomartr
  download records, never from the name; references without one, or with conflicting evidence, are marked unverified
  with the reason. Option `RiboCrypt.genome_metadata` (file, or FALSE).
* Genomes table columns: organism, common name, assembly accession (linked, twin below, unverified flag with the
  reason on hover), assembly name, annotation (linked), GO annotated (%), studies, libraries, experiments, taxid
  last. Lineage, group and kingdom left the main table (organism tooltip and the card).
* The genome card adds "Assembly and annotation" (accessions, evidence, links) and "GO support" (GO store coverage,
  sources, GO release and build date from `gene_sets/go/SOURCE.txt`, number of studies with stored GO enrichment).

## Differential tab: faster clicks (2026-12-18)

* The volcano / MA / 2D / 3D plot is cached app-wide (all sessions) by the content of its inputs, so a study,
  contrast or view another user (or this user) already drew is served from the cache instead of being rebuilt.
* Hover text is sent once per trace as a `hovertemplate` with the per-gene values in `customdata` instead of one
  HTML string per point: 30-40 % less data per redraw (3.2-3.7 MB -> 1.5-2.6 MB), same hover text (tested against the
  old text for every plot type; the 3D phone view keeps its per-point text).
* The results table widget and the GO enrichment dot plot, heatmap and table are memoised / cached by content; the
  gene search box is not re-sent when the gene set is unchanged (another contrast of the same study).
* Warm clicks (second session, local): contrast change 3.0 -> 1.6 s, study change 3.0 -> 2.2 s, volcano 1.4 -> 0.9 s,
  2D 2.0 -> 1.2 s, opening the tab 3.5 -> 2.8 s. No visible change.

## Extra browser track replaces the main track (2026-12-17)

* With the extra track switched on (unlocked sessions, provider supports the organism), the provider's values now
  replace the coverage of the browser's library tracks instead of being drawn as an extra panel at the bottom: same
  track position and height, frame colours, display mode (columns / lines / area, dynamic display), smoothing, log
  scale and frame subset as the observed track. Switched off, the observed tracks come back (the plot cache key
  changes, so toggling redraws). Every track asks the provider for its own library: runs, a merged library
  (all_merged-*, by folder) or a selection / observatory group (the "All merged" group and groups routed to a merged
  library are passed as merged libraries). A track the provider has no data for (NULL) keeps its observed coverage
  and gets " (observed)" in its label; the status line under the toolbar names the provider. It reuses the per-track
  hook of the coverage transform (observed counts stay in `count_obs` for the coverage export and explain mode) and
  takes precedence over the coverage transform while on. Summary / animate tracks bind replaced and observed profiles
  with `fill = TRUE`.

# RiboCrypt 1.15.7 (app v2 phase 2)


## Ribosome loading animation (2026-12-17)

* Output spinners (`shinycssloaders::withSpinner()` call sites) now go through `rc_spinner()`: the pulsing bars are
  replaced by an inline-SVG circular polysome (five ribosomes moving round a closed-loop mRNA, nascent chains longer
  downstream; pure CSS, transform only, static under prefers-reduced-motion). `options(RiboCrypt.loader = "dots")`
  restores the old shinycssloaders spinner.

## Extra browser track: merged experiments (2026-12-17)

* Fix: with a merged experiment (all_merged-*, libraries without run ids) the extra track stayed off, so ticking it
  and pressing Update plot on the start view (e.g. ATF4 on all_merged-Homo_sapiens) drew nothing. The browser now
  tells the provider which merged libraries it shows (`track(..., merged = list(<merged folder> = <runs>))`, used only
  when the provider's track() takes `merged` or `...`): merged experiments in Tracks, the observatory group holding all
  libraries ("All merged") and selection groups routed to a merged library, mirroring how the browser itself draws
  the precomputed merged track. Providers can then read their own precomputed merged data instead of summing libraries.
  Selection groups now pass their own runs (before: every run of the collection).
* The controller cache key includes the provider identity (option value + data version) when the track is on in an
  unlocked session (`track_ext_cache_key()`); locked sessions still never resolve the provider.

## Extra browser track: default provider location (2026-12-17)

* When `RiboCrypt.track_provider` is unset, a provider file at `<data root>/private_tracks/provider.R` (data root =
  parent of ORFik's processed data folder) is used, but only if the key file `~/.sealed_keys/private_tracks.key`
  (option `RiboCrypt.track_provider_key`) also exists; otherwise the feature stays inert. Still shown only to unlocked
  sessions; `options(RiboCrypt.track_provider = FALSE)` turns the default off. Provider files are sourced with
  `provider_dir` (their own directory) defined.

## Global / differential: GO enrichment public, no plot jump (2026-12-16)

* Differential > Enrichment (GO) is public: it no longer needs the experimental unlock. A species or study without
  GO products (or with an unreadable one) shows an empty state.
* The Differential plot no longer jumps down and back every few seconds: the loading note above it now shows only while
  an 'Update plot' draw runs (`.rc-when-drawing`, buttons marked `data-rc-draw`), not on every busy moment of the server.
* Pathways lock message: says only that the feature is experimental and how to unlock it.
* Async heatmaps are the default: `RiboCrypt.async_heatmap` is TRUE when unset (2 workers, `RiboCrypt.async_workers`)
  whenever mirai, nanonext and promises are installed and the workers start; otherwise the synchronous path, silently.
  `options(RiboCrypt.async_heatmap = FALSE)` still turns it off.

## Share links: one link-state mechanism (2026-12-13)

* Precedence: a link that carries any selection or view setting wins as a whole over restored state (the last
  selection of Select is not restored over it, also when another collection was opened first); keys the link does not
  carry use the defaults. One key list (`rc_link_state_keys()`) is used by R and by the browser-side restore check.
* Per-level link schema (`rc_link_schema()`): QC Library links carry the Frame usage mapper and the Start/stop
  metaprofile landmark; QC Collection links carry scope, grouping, histogram metric, scatter axes and colour. Values
  equal to the default are left out; invalid values are dropped with a notice; metric selects are applied when the
  collection lists them.
* Heatmap links are a named preset plus overrides (`preset=` + packed `hv=`): collapse, ranking, stretch, anchor,
  sidebar, normalisation, smoothing, frames and region travel; returning the controls to the preset gives the plain
  preset link again. Draw-time controls come from the drawn result. A link's state is read back before the plot is
  drawn (no fixed delay).
* After a link or jump is resolved (e.g. a gene of another species replaced), the address bar is replaced with the
  link of the shown view. "Open in Tracks / Heatmap" from a table row uses the remembered gene only when the row's
  species has it.
* "Meta-loci of this set" hands over the libraries plotted in the Heatmap (in the selection's groups) and says how many
  of the selection that is.

## Optional coverage transform plug-in point (2026-12-13)

* Tracks can apply a display transform to frame-coloured coverage tracks from a runtime-registered provider
  (`options(RiboCrypt.coverage_transform = <list | package | .R file>)` or an AES-256-GCM encrypted plug-in bundle via
  `options(RiboCrypt.private_bundle_config = <DCF file: bundle, key, label>)`). It is an experimental feature
  (`cov_transform`): the switch appears in the browser settings only for unlocked sessions, the provider is loaded only
  when an unlocked session switches it on, and plot cache keys include its state. Single libraries, merged tracks and
  selection / collection groups (positions x libraries matrix per group) are supported; heatmaps and the megabrowser
  never transform. Observed counts are kept (`count_obs`): the coverage export and explain mode use them. Without a
  provider nothing changes.

## Home wheel: most-studied species emphasised (2026-12-11)

* Species with more than 1,000 Ribo-seq libraries (human, mouse, S. cerevisiae, E. coli) are emphasised on the Home
  wheel as in paper Fig. 1A: larger name (1.18x, Homo sapiens 1.35x), a wider slot on the circle so the larger name
  touches no neighbour (1.3 / 1.5 tip slots; json `span`, tip `slot`), and a larger silhouette sized by ink instead of
  by its box (raised to the upper-quartile visual weight of all icons, then 1.15x / 1.3x), so thin shapes such as the
  standing human grow visibly. One source for the app and the paper: the `emphasis` block of `atlas_tree.json`
  (numbers in `inst/scripts/build_home_atlas_tree.R`), which the paper script reads.

## Ortholog view: motif isoform by default (2026-12-11)

* When the selected gene has a built-in motif (`inst/motifs/known_motifs.csv`), the reference isoform defaults to one
  that carries it (the isoform it was published on first, e.g. XBP1 -> ENST00000216037, XBP1u), so the motif box
  shows on first open; other genes keep the default (primary isoform, else the longest CDS).

## Home wheel as in the paper figure (2026-12-10)

* The species wheel on Home follows Fig. 1A of the paper: every silhouette is tied to its species name by a leader line,
  and neighbouring species of one family share one silhouette (arc along their names, e.g. the Saccharomyces yeasts).
  The layout (icon runs, positions on two tracks, leaders, arcs) is computed by `inst/scripts/build_home_atlas_tree.R`
  and stored in `inst/home/atlas_tree.json` (version 2), so the browser only draws it. The tree now has the 125
  species of the paper (13 more than before), larger names and a wider gap for the scale.
* Hovering a species enlarges its silhouette to 2.2x (1.4x on touch) and thickens its connector; hovering a silhouette
  marks all species it stands for, and a click on it opens the species when it stands for one.
* All 125 tree species have a silhouette (84 icons, 21 shared): CC BY-SA images are shipped too, and the credits
  ("About the tree and image credits", `inst/home/ATTRIBUTION.md`) link every image and its exact licence and name the
  credited author. The rat uses a CC0 image (the paper's is CC BY-NC-SA; `inst/scripts/home_icon_overrides.tsv`).
  Synechocystis is labelled "Synechocystis" as in the paper.
* The wheel takes the card width (no fixed 860 px cap, which made it look smaller in wide browser windows).

## Contact page (2026-12-10)

* New top-level tab "Contact" right of the Tutorial (`contact_ui()`, tab value `contact`, `#contact`): creators and
  affiliations, a feedback button (Google Form, new tab), the Discord community (access on request, mail link) and links
  to the source code, GitHub issues and the Bioconductor package. Static page, no server part; the context bar,
  the back-link and the first-visit strip are hidden on it.

## Protein structure and unlock fixes (2026-12-03)

* Clicking a transcript name in the annotation track works in the Tracks (selection groups), observatory and
  explorer browsers: the per-residue Ribo-seq colouring read `reads[[1]]` of their coverage matrix (a number) and
  failed with "unable to find an inherited method for function 'mcols' for signature x = 'numeric'".
* Predicted translon structures: the lookup (`translon_structure_ids()`, `pep_id_to_path()`) searched folders
  1..18 (`seq(0:17)`) and never folder 0 (957 human models); new helper `translon_structure_dirs()`.
* Experimental unlock: a correct code gives a green confirmation, an "Unlocked" pill and a persistent
  "Collaborator access on" badge; a wrong code (or rate limiting) gives a red notification and status.

## Protein structure viewer (2026-12-03)

* New structure viewer (NGL from NGLVieweR, loaded on the first structure): colour by Ribo-seq coverage (reads per
  codon of the displayed libraries, log2 option), AlphaFold pLDDT, secondary structure, UniProt domains / features,
  rainbow N -> C or hydrophobicity; cartoon, cartoon + surface, surface, sticks, spheres or backbone; light / white /
  dark / black background; spin, reset, fullscreen, PNG download; residue hover; phone layout. Colourings and
  settings run in the browser (no server round trip).
* Structure cache per reference: `<ref>/protein_structures/` (`index.csv`, `cds/<tx>.cif.gz`,
  `cds/<tx>.residues.tsv`, `translons/`), read before the legacy translon / uORF folders and the online fetch;
  `build_cds_structure_cache()` (internal) fills it from local AlphaFold DB files.
* Full human index: `build_mane_structure_index()` (internal) adds one row per MANE transcript with a single-fragment
  AlphaFold DB model, pointing to the model (no copy), residues in one shared `cds_residues.fst` (row range per
  transcript); MANE proteins not identical to UniProt get the Ribo-seq colouring placed by codon.
  `build_translon_structure_index()` registers the legacy predicted translon models (rows point into
  `protein_structure_predictions/`); `pep_id_to_path()` and `translon_structure_ids()` read the index first, the
  legacy folders still work. Index `file` paths may leave the cache folder (`../`) or be absolute.
* Online AlphaFold fetch keeps mmCIF (AlphaFold DB v6 answers 403 for .pdb), downloads each model to its own file
  and drops failed downloads (an error page was saved as the structure).

## Selection flow cleanup (2026-12-03)

* Single locus > Heatmap: the static (ComplexHeatmap) renderer is retired; the interactive heatmap is the only
  view (save a picture with the plot toolbar's camera button). The "Renderer" choice, the static render path
  (`mb_static_subplot_shiny()`, `mb_mid_image_shiny()`, `megabrowser_complex_heatmap()`, `plotly_image_from_plot()`)
  and the ComplexHeatmap import are removed (`base64enc` and `ragg` left Suggests). An old saved input or link
  with `plotType=ggplot2` is ignored and draws the interactive heatmap.
* Tracks "Copy link" carries the selection: while Tracks draws selection groups, the link is
  `?level=single_locus&target=browser&locus=&subset=&collection=` plus the display settings (same groups on open);
  without a selection it is the classic `?dff=&gene=&tx=&library=` link as before.
* The RiboCrypt plot toolbar button has a valid icon box (was the console error `<svg> attribute viewBox: "0 0 NaN"`).
* Removed the unused `observatory_selection_cache_key()`.

## Selection flow: Select > Browse removed (2026-12-03)

* Single locus (Tracks + Heatmap) is the only browser. The Select > Browse sub-page and its server
  (`observatory_browser_page.R`) are removed; Select is the library selector (UMAP, groups, level chooser).
* Requests that opened Browse (MegaBrowser "Open in track browser", gene card, app search, table row actions,
  `?level=single_locus&target=browser` share links) open Single locus > Tracks with the request (`v2$request`).
* Old links keep working: `#Observatory?obs_state=...` with the Browse view, `?level=select&tab=Browse` and
  `?level=select&view=browser` open Tracks with the same locus, collection and selection groups.
## Speed: Plotly per session, slim plots on the v2 pages, Meta-loci heatmap as float32 (2026-12-03)

* Plotly (3.5 MB) is no longer run by the page before DOMContentLoaded: the page only preloads it and each session
  loads it through Shiny's message queue right after connecting (`options(ribocrypt.observatory_plotly_preload =
  "session")`, new default; "defer" keeps the old behaviour). Desktop medians of 3 cold page loads (master -> this):
  DOMContentLoaded 1.0-1.4 s -> 0.4-0.7 s, Shiny connected 1.4-1.9 s -> 0.9-1.3 s, first plot drawn earlier by
  0.7-1.4 s on Census, Meta-loci, Gene, Codon atlas and Ortholog (Global / Differential unchanged: compute bound).
* Census, Codon atlas, Differential, Global, Meta-loci and Ortholog plots are sent without plotly's build state
  (`rc_render_plotly`): Global scatter 1.07 MB -> 0.55 MB, box 395 -> 222 KB, Differential plot 6.2 -> 3.1 MB,
  Ortholog plot 525 -> 265 KB, Census species map 36 -> 23 KB.
* Meta-loci heatmap matrices travel as float32 (inline base64, or by reference over HTTP when >= 256 KB, the
  MegaBrowser blob route): desktop heatmap message 3.3 MB -> 161 KB + 463 KB compressed fetch (session total
  7.2 MB -> 0.2 MB), first draw 5.2 s -> 4.1 s; phone 894 KB -> 367 KB. Hover shows 4 significant digits (the
  precision the values already had).

## Speed: Single locus > Gene (2026-12-02)

* Gene tab click 1.9 s -> 0.15 s warm and 3.0 s -> 0.15 s on the first visit after a 3 s read (module and start
  gene built in idle time, `options(ribocrypt.gene_card_prewarm = FALSE)`; the hidden tab keeps its width until the
  card is drawn, so showing it needs no relayout). Gene change ~1.0-1.2 s -> 0.38-0.45 s (first screen 0.26-0.30 s)
  for a gene seen before in the process, 0.5 s for a gene highlighted in the gene list before the click (prefetch,
  `options(ribocrypt.gene_card_prefetch = FALSE)`), 0.6-0.7 s for a new gene clicked at once.
* Data (`speed_gene_card.R`): one memoised card per (collection, gene, grade-D setting) shared by sessions; product
  Run list read and checked once per product files; hashed gene lookup; per-Run metadata join made once instead of
  per gene; vectorised study medians and group statistics (exact `stats::median` / `quantile` values); translon rows
  indexed by gene; library sizes read once per file; product files read into the OS file cache at app start.
* Plots: payload built once per card and settings without `plot_ly()` / `plotly_build()` (template per plot
  structure, same JSON as before, tested byte for byte), sent without the builder's copy of the data (half the size),
  and redrawn with `Plotly.react` instead of purge + `newPlot` (`inst/js/plotly_react_update.js`, only for
  `rc-plotly-react` outputs). Header, tiles and expression plot are sent before the panels below them.
* App start: default collection's card computed (`options(ribocrypt.gene_card_preload = FALSE)` to skip, ~1-3 s).
* Values unchanged (DOM signatures of 14 genes identical; R checksums of 307 genes identical).

## Speed: Translons Atlas, Table and Card (2026-12-02)

* The work the Translons page did per session is done once per process and table version and shared by all
  sessions (`speed_translon_page.R`): stored table read, prepared table (genome start codons, TI columns), table
  widget with its 60,784 links (built without the app URL; each URL only prefixes the link column), atlas
  figure. For the default species this is done at app start (`options(ribocrypt.translon_preload = FALSE)` to skip,
  ~3-5 s of the start) and the module is built in idle time after a page load
  (`options(ribocrypt.translon_module_prewarm = FALSE)`).
* Table: rendered once (was three times while the filter inputs arrived with their defaults); a filter that drops
  no row no longer copies the table; table and card render in the flush of the click (no extra round trip).
* Card: TI start-site candidates parse only the coordinates of the translon's transcript (was all rows, ~0.8 s).
* A share link to a table or card no longer builds and draws the Atlas it leaves.
* Values unchanged (widget data, prepared table and card checksums identical).

## Speed: Tutorial showcase -> MegaBrowser (2026-12-02)

* Showcase "Open view" opens the card in the running session (no page reload; the address bar still gets the
  card's link, the link itself still works for new tabs and sharing). ATF4 card, click to heatmap: 3.7-4.9 s -> ~1.2 s.
* MegaBrowser: module prepared in the background after the first Tutorial visit
  (`options(ribocrypt.megabrowser_prewarm = FALSE)` to switch off); controller cache shared across sessions
  (`shinyjs` timer inputs left the cache key); plot containers sent with the request (heatmap in the same flush as
  the table); a request for the selected gene skips the gene round trips; leaders annotation read once per process.
* Select: QC grades for the preset chips are read when the page shows, not during its background preparation.

## Navbar and navigation

* Navbar: Home, Select, Single locus, Meta-loci, Global / differential, **Translons** (Atlas, Table, Card,
  Downloads), **QC** (Library, Study, Collection), **Data** (Samples, Studies; was "QC / metadata"), Tutorial, and a
  **search box** (gene / Ensembl id, translon pep ID, study GSE / PRJNA / SRP, Run) on the right.
* `rc_view_request()` levels `translons`, `qc`, `data` and fields `run`, `study`, `translon`, `organism`; target
  `ortholog` (translon card -> Ortholog view). Each level has a **Copy link** button (relative `?level=...` URL with
  locus / locus set / subset / `collection=`); share links and the tutorial use the same format.
* Home: interactive atlas tree (paper Fig. 1A, PhyloPic silhouettes with redistributable licences,
  `inst/home/ATTRIBUTION.md`); a species click opens Select with its collection and UMAP (species without a
  collection open their merged track in the Browser). The "Choose your data" sample search card is removed.
* Removed pages redirect (`rc_legacy_tab_redirects()`): `#SRA search` -> Data / Studies, `#UMAP` -> Select,
  `#Frame bias` and `#FastQ report` -> QC, `#QC / metadata` -> Studies. Kept tab values are unchanged.

## New and changed pages

* Translons: species atlas (class counts in home-tree order), filterable table with plots that follow the
  filter, translon card (evidence, start-site support from initiation-inhibitor tracks after M. Świrski,
  conservation, jumps), downloads. Products: `translon_atlas_summary.fst` (`RiboCrypt.translon_atlas`),
  `translon_ti_support.fst` (`RiboCrypt.translon_ti_support`), TI track option `RiboCrypt.translon_ti_track`.
* QC explorer: grades A-D (`qc_grades.R`, thresholds in one place), per-library panels against study and
  collection ranges, study and collection views; stored products only (`RiboCrypt.library_qc` and
  `RiboCrypt.qc_*` options; digestion calls only with `RiboCrypt.qc_digestion`). "Periodicity at a gene" moved
  into QC -> Library; the fastp report is a link in the library card.
* Megabrowser: heatmaps above 1,000 libraries are binned by rows within clusters / groups (full rows on y zoom),
  the matrix travels as base64 float32 (ATF4 human: 77.5 -> 7.3 MB); app-level Shiny cache 1 GB
  (`RiboCrypt.app_cache_mb`, needs Imports `cachem`).
* Oligo-A flag lane (runs of >= 8 A, SSU capture artefact, M. Świrski) in the Browser and the MegaBrowser gene
  track; on automatically for SSU libraries (setting "Oligo-A runs").
* Tutorial v2 (`inst/tutorial/tutorial_v2.md`, rendered in the page, no iframe): one section per level with
  example links that open the app in that state. The in-app help buttons jump to its sections.
  `inst/rmd/tutorial.rmd` stays as the source of the app vignette.

## Removed

* SRA search page (`page_sra_search.R`: live NCBI query from the app), the organism UMAP page
  (`page_organism_UMAP.R`, `umap_ui` / `umap_server`; the plot builders used by the Observatory moved to
  `observatory_umap_plot.R`), the FastQ report page (`page_fastq.R`, `get_fastq_page`; report serving kept in
  `qc_fastp_report.R`), the Frame bias page (`quality_ui` / `quality_server`, `quality_plots.R`), the served
  v1 tutorial (`inst/rmd/tutorial.html`, `tutorial_files/`) and two unused tutorial images. No exported function
  was removed.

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
