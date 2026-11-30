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
