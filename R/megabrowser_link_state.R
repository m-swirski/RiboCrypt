# Heatmap link state (2026-12-13, daily QA 01): a named preset plus explicit overrides.
#
# The link carries `preset=<id>` (the base: a paper preset applied in the session or opened by a link) and `hv=` (packed
# JSON of every control that differs from that base: collapse, ranking, stretch, anchor, sidebar, normalisation, ...).
# Without a preset the base is the page defaults. Returning the controls to the preset gives its canonical link again
# (`preset=` only). Opening the link applies base + overrides; old links (`preset=` alone, `min_reads=`) open as before.
# Draw-time controls (transcript region, smoothing, frames, normalisation) are taken from the last drawn result, display
# controls (collapse, ranking view) from the inputs, so count, plot and link describe the same result.

#' Page defaults of the Heatmap controls that come from the app's browser options
#'
#' Link audit 2026-12-16 (1a): Genomic view, Collapse introns and its flank change the plotted positions (ATF4 149 vs
#' 162), so a link carries them; their defaults are the app's options (default_view_mode, collapsed_introns_width,
#' full_annotation), so a link of a genomic-default app still says "transcript view" explicitly when it differs.
#' @param browser_options named character (app options) or NULL
#' @return list(kmer, viewMode, collapsed_introns_width, other_tx)
#' @keywords internal
megabrowser_link_page_defaults <- function(browser_options = NULL) {
  opt <- function(k, d) {
    v <- if (!is.null(browser_options) && k %in% names(browser_options)) browser_options[[k]] else NULL
    if (is.null(v) || length(v) != 1L || is.na(v) || !nzchar(as.character(v))) d else v
  }
  k <- suppressWarnings(as.integer(opt("default_kmer", 1))); if (is.na(k)) k <- 1L
  w <- suppressWarnings(as.numeric(opt("collapsed_introns_width", 30))); if (is.na(w)) w <- 30
  list(kmer = k, viewMode = identical(as.character(opt("default_view_mode", "tx")), "genomic"),
       collapsed_introns_width = w, other_tx = isTRUE(as.logical(opt("full_annotation", FALSE))))
}

#' Default values of the Heatmap controls a link carries
#' @param default_kmer numeric, browser_options["default_kmer"], or a megabrowser_link_page_defaults() list
#' @keywords internal
megabrowser_link_defaults <- function(default_kmer = 1) {
  page <- if (is.list(default_kmer)) default_kmer else list(kmer = default_kmer)
  k <- suppressWarnings(as.integer(page$kmer)); if (length(k) != 1L || is.na(k)) k <- 1L
  w <- suppressWarnings(as.numeric(page$collapsed_introns_width %||% 30)); if (length(w) != 1L || is.na(w)) w <- 30
  c(list(region_type = "leader+cds", kmer = k, frame = FALSE, normalization = unname(megabrowser_normalizations())[1],
         relative_reference = FALSE, collapsed_clusters = FALSE, collapsed_translons = FALSE,
         # coordinate mode and region (link audit 2026-12-16, 1a)
         viewMode = isTRUE(page$viewMode), collapsed_introns = FALSE, collapsed_introns_width = w,
         extendLeaders = 0, extendTrailers = 0, other_tx = isTRUE(page$other_tx)),
    megabrowser_rank_view_defaults())
}

#' Controls whose value is read when the plot is drawn (the rest change the display at once)
#' @keywords internal
megabrowser_link_draw_keys <- function() c("region_type", "kmer", "frame", "normalization", "viewMode", "collapsed_introns",
                                           "collapsed_introns_width", "extendLeaders", "extendTrailers", "other_tx")

#' User-facing labels of the Heatmap link controls (mismatch messages)
#' @keywords internal
megabrowser_link_labels <- function() {
  c(region_type = "Transcript region", kmer = "Smoothing window", frame = "Split by reading frame",
    normalization = "Normalization", relative_reference = "Relative to reference", collapsed_clusters = "Collapse clusters",
    collapsed_translons = "Collapse translons", viewMode = "Genomic view", collapsed_introns = "Collapse introns",
    collapsed_introns_width = "Intron flank kept when collapsed", extendLeaders = "Extend 5'", extendTrailers = "Extend 3'",
    other_tx = "All isoforms", min_count = "Minimum reads per library", rank_by = "Rank by")
}

#' Controls of a link that the drawn result does not have (read-back of the rendered state)
#' @param want named list, the state the link asked for (megabrowser_link_decode() settings + view)
#' @param got named list, the controls of the drawn result (megabrowser_link_values() + drawn controls)
#' @return character keys that differ (keys missing from `got` count as different)
#' @keywords internal
megabrowser_link_mismatch <- function(want, got) {
  keys <- names(want)
  keys[!vapply(keys, function(k) !is.null(got[[k]]) && megabrowser_link_same(got[[k]], want[[k]]), logical(1))]
}

#' Warning text of a Heatmap link whose controls did not all apply (NULL when all did)
#' @param keys character, megabrowser_link_mismatch()
#' @keywords internal
megabrowser_link_mismatch_message <- function(keys) {
  if (!length(keys)) return(NULL)
  lab <- megabrowser_link_labels()
  shown <- ifelse(keys %in% names(lab), lab[keys], keys)
  paste0("This link's ", paste(shown, collapse = ", "), " did not apply: the Heatmap shows another view than the link's.",
         " Set the control(s) and press Update plot.")
}

#' Base values of a link: the preset's controls (min_count is the separate `min_reads=`), or the defaults
#' @param preset NULL or a megabrowser_share_preset_ids() id
#' @keywords internal
megabrowser_link_base <- function(preset = NULL, default_kmer = 1) {
  d <- megabrowser_link_defaults(default_kmer)
  if (is.null(preset) || !preset %in% names(megabrowser_share_preset_ids())) return(d)
  st <- megabrowser_preset_state(megabrowser_share_preset_ids()[[preset]])
  v <- c(st$settings, st$view)
  utils::modifyList(d, v[intersect(names(v), names(d))])
}

#' Same value? (inputs arrive as numbers / logicals / strings; links as JSON)
#' @keywords internal
megabrowser_link_same <- function(a, b) {
  if (is.null(a) || is.null(b) || length(a) != 1L || length(b) != 1L) return(identical(a, b))
  if (is.logical(b)) return(identical(isTRUE(as.logical(a)), isTRUE(b)))
  if (is.numeric(b)) { x <- suppressWarnings(as.numeric(a)); return(!is.na(x) && isTRUE(all.equal(x, as.numeric(b)))) }
  identical(as.character(a), as.character(b))
}

#' Value of a control as the type of its default (NULL when missing or not convertible)
#' @keywords internal
megabrowser_link_coerce <- function(v, like) {
  if (is.null(v) || length(v) != 1L || (is.atomic(v) && is.na(v))) return(NULL)
  if (is.logical(like)) return(isTRUE(as.logical(v)))
  if (is.integer(like)) { x <- suppressWarnings(as.integer(v)); return(if (is.na(x)) NULL else x) }
  if (is.numeric(like)) { x <- suppressWarnings(as.numeric(v)); return(if (is.na(x)) NULL else x) }
  as.character(v)
}

#' Current values of the link controls
#' @param values shiny input or named list
#' @return named list (keys of megabrowser_link_defaults(); missing inputs are left out)
#' @keywords internal
megabrowser_link_values <- function(values, default_kmer = 1) {
  d <- megabrowser_link_defaults(default_kmer)
  out <- lapply(names(d), function(k) megabrowser_link_coerce(tryCatch(values[[k]], error = function(e) NULL), d[[k]]))
  names(out) <- names(d)
  Filter(Negate(is.null), out)
}

#' Link settings of the Heatmap controls: preset base + overrides
#'
#' @param values named list (megabrowser_link_values())
#' @param preset NULL, or the preset applied in the session (the base while it is set); NULL: a preset whose controls
#'  all equal `values` is the base, else the defaults
#' @param default_kmer numeric
#' @return list(preset = id or NULL, hv = packed overrides or NULL)
#' @keywords internal
megabrowser_link_encode <- function(values, preset = NULL, default_kmer = 1) {
  if (is.null(preset) || !preset %in% names(megabrowser_share_preset_ids())) {
    # a preset whose controls all equal the values (minimum reads travel separately as min_reads=)
    preset <- NULL
    for (id in names(megabrowser_share_preset_ids())) {
      b <- megabrowser_link_base(id, default_kmer)
      if (all(vapply(names(b), function(k) megabrowser_link_same(values[[k]], b[[k]]), logical(1)))) { preset <- id; break }
    }
  }
  base <- megabrowser_link_base(preset, default_kmer)
  diff <- list()
  for (k in names(base)) if (!is.null(values[[k]]) && !megabrowser_link_same(values[[k]], base[[k]])) diff[[k]] <- values[[k]]
  hv <- if (length(diff)) rc_url_pack(as.character(jsonlite::toJSON(list(v = rc_link_schema_version(), s = diff),
                                                                    auto_unbox = TRUE, digits = NA)))
  list(preset = preset, hv = hv)
}

#' Heatmap controls a request asks for: base (preset or defaults) + the link's overrides
#'
#' @param r rc_view_request
#' @return NULL when the request carries neither `preset=` nor `hv=` (old links: the page keeps its controls), else
#'  list(preset = id or NULL, settings, view) in the shape of megabrowser_preset_state() (min_count only with a preset)
#' @keywords internal
megabrowser_link_decode <- function(r, default_kmer = 1) {
  preset <- rc_view_request_setting(r, "preset")
  if (!is.null(preset) && !preset %in% names(megabrowser_share_preset_ids())) preset <- NULL
  hv <- rc_view_request_setting(r, "hv")
  over <- if (!is.null(hv)) tryCatch(jsonlite::parse_json(rc_url_unpack(hv), simplifyVector = FALSE)$s, error = function(e) NULL)
  if (is.null(preset) && !length(over)) return(NULL)
  base <- megabrowser_link_base(preset, default_kmer)
  for (k in intersect(names(over), names(base))) {
    v <- megabrowser_link_coerce(over[[k]], base[[k]])
    if (!is.null(v)) base[[k]] <- v
  }
  view_keys <- names(megabrowser_rank_view_defaults())
  settings <- base[setdiff(names(base), view_keys)]
  if (!is.null(preset)) settings$min_count <- megabrowser_preset_state(megabrowser_share_preset_ids()[[preset]])$settings$min_count
  list(preset = preset, settings = settings, view = base[view_keys])
}

#' Inputs to read back before the Heatmap draws a link's state: the draw-time controls and the minimum reads
#' (display controls act on the shown result at once)
#' @param state megabrowser_link_decode() result
#' @param min_reads numeric or NULL, the link's `min_reads=`
#' @return named list input id -> value
#' @keywords internal
megabrowser_link_expected <- function(state, min_reads = NULL) {
  s <- state$settings
  out <- s[intersect(megabrowser_link_draw_keys(), names(s))]
  mc <- min_reads %||% s$min_count
  if (!is.null(mc)) out$min_count <- mc
  out
}

#' Run `then(ok, missing)` once the inputs hold the expected values (read-back), or after `timeout_s` with ok = FALSE
#' @keywords internal
megabrowser_when_inputs <- function(input, expected, then, timeout_s = 10) {
  rc_link_confirm(input, expected, function(ok, missing = character()) then(ok, missing), timeout_s = timeout_s)
}

#' Selection a Heatmap hands to another page: the plotted libraries, not the larger active selection (daily QA
#' 2026-12-13 02)
#'
#' The Heatmap may plot fewer libraries than the active selection (minimum reads, ranking, visible groups). A handoff
#' carries the plotted run IDs, in the selection's groups when there is one, and says which cohort it is.
#' @param subset rc_subset or NULL (all libraries of the collection)
#' @param plotted character, runs plotted in the Heatmap
#' @param all_runs character, runs of the collection (used when `subset` is NULL)
#' @param organism character(1)
#' @return list(subset = rc_subset or NULL (unchanged: all libraries), n_plotted, n_selection, note = character(1) or NULL)
#' @keywords internal
rc_handoff_plotted_subset <- function(subset, plotted, all_runs, organism) {
  plotted <- unique(as.character(plotted))
  selection <- if (is.null(subset)) unique(as.character(all_runs)) else unique(unlist(subset$groups[rc_subset_group_names(subset)], use.names = FALSE))
  n_sel <- length(selection); n_plot <- length(intersect(plotted, selection))
  same <- list(subset = subset, n_plotted = n_plot, n_selection = n_sel, note = NULL)
  if (!length(plotted) || !n_plot || n_plot == n_sel) return(same)
  out <- if (is.null(subset)) {
    rc_subset(list(`Plotted in Heatmap` = intersect(selection, plotted)), organism, source = "manual",
              label = sprintf("Plotted in Heatmap (%s libraries)", format(n_plot, big.mark = ",")))
  } else {
    x <- rc_subset_restrict(subset, plotted)
    if (!is.null(x)) x$label <- sprintf("%s, plotted in Heatmap (%s libraries)", subset$label, format(n_plot, big.mark = ","))
    x
  }
  if (is.null(out)) return(same)
  list(subset = out, n_plotted = n_plot, n_selection = n_sel,
       note = sprintf("Sent the %s libraries plotted in the Heatmap (of %s in %s); the target page may exclude more by its own threshold.",
                      format(n_plot, big.mark = ","), format(n_sel, big.mark = ","),
                      if (is.null(subset)) "the collection" else "the active selection"))
}

#' Split a link's Heatmap state into what the drawn result must have and what the display controls must reach
#'
#' Draw-time controls (and the minimum reads) are compared with the drawn result at once; display controls (collapse,
#' ranking view, ...) are applied to the shown result as they arrive, so they are checked over a short time, and only
#' those the link sets away from the page defaults (a control at its default has nothing to restore).
#' @param want named list, the link's state (settings + view, min_count)
#' @param default_kmer numeric or megabrowser_link_page_defaults() list
#' @return list(draw = named list, display = named list)
#' @keywords internal
megabrowser_link_check_split <- function(want, default_kmer = 1) {
  d <- megabrowser_link_defaults(default_kmer)
  draw_keys <- c(megabrowser_link_draw_keys(), "min_count")
  display <- want[setdiff(names(want), draw_keys)]
  display <- display[vapply(names(display), function(k) is.null(d[[k]]) || !megabrowser_link_same(display[[k]], d[[k]]), logical(1))]
  list(draw = want[intersect(names(want), draw_keys)], display = display)
}
