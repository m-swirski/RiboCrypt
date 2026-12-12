# Explainability round 5 (Håkon 2026-12-12): window evidence card (R5-04), residual lane (R5-05),
# one-study vs recurrent signal (R5-07) and an explainability export with manifest (R5-09).
# Private feature: everything here runs only for sessions where experimental_feature_enabled(, "explain").

#' Click payload of a window bar: "rcexplain|<transcript>|<window start (transcript nt)>".
#' @noRd
explain_window_customdata <- function(dt) {
  if (is.null(dt$tx_id) || !nrow(dt)) return(NULL)
  paste("rcexplain", dt$tx_id, dt$start, sep = "|")
}

#' Parse a click payload; NULL unless it is a window payload.
#' @noRd
explain_window_click_parse <- function(x) {
  x <- as.character(unlist(x))[1]
  if (is.na(x) || !startsWith(x, "rcexplain|")) return(NULL)
  p <- strsplit(x, "|", fixed = TRUE)[[1]]
  if (length(p) != 3L || !nzchar(p[2])) return(NULL)
  start <- suppressWarnings(as.integer(p[3]))
  if (is.na(start)) return(NULL)
  list(tx = p[2], start = start)
}

#' What the store says about one-study vs recurrent signal of a window (R5-07).
#'
#' Stores up to v118m carry no per-study counts or replication halves; the only study-level
#' information is the model's status class "study-specific" (excess driven by one study) and the
#' all-mapper status as a robustness check. The label states this limit.
#' @param status,status_all character vectors (decoded status levels)
#' @return list(label = short per-window label, detail = per-window sentence, limit = store limit sentence)
#' @noRd
explain_window_replication <- function(status, status_all) {
  n <- length(status)
  status_all <- rep_len(as.character(status_all), n)
  one <- !is.na(status) & status == "study-specific"
  mapper_diff <- !is.na(status) & !is.na(status_all) & status != status_all
  label <- ifelse(one, "one study (model class study-specific)",
                  ifelse(is.na(status), "unknown", "not flagged as one-study"))
  label <- ifelse(mapper_diff, paste0(label, "; mapper-sensitive"), label)
  detail <- ifelse(one, "The model classified this excess as study-specific: it is driven by one study, not recurrent.",
                   ifelse(is.na(status), "No status for this window.",
                          "The model did not classify this window as study-specific (no one-study flag)."))
  detail <- ifelse(mapper_diff, paste0(detail, " Status differs between unique mappers (", status,
                                       ") and all mappers (", status_all, ")."), detail)
  list(label = label, detail = detail, limit = explain_replication_limit())
}

#' @noRd
explain_replication_limit <- function() {
  paste("This store has no per-study counts or replication halves: number of supporting studies,",
        "direction consistency and leave-one-study-out are not available.")
}

#' Residual of a window: log2((O+1)/(E+1)) and O - E.
#' @noRd
explain_window_residual <- function(O, E) list(log2oe = log2((O + 1) / (E + 1)), diff = O - E)

#' Residual lane (R5-05): one lane per transcript, bar = log2((O+1)/(E+1)) around a zero line
#' (red = excess, blue = deficit), clamped to +-3 for display (hover gives the exact value).
#' @noRd
explain_residual_panel <- function(ex, display_range, clamp = 3) {
  dt <- ex$residual
  r <- explain_window_residual(dt$O, dt$E)
  v <- pmax(pmin(r$log2oe, clamp), -clamp)
  nl <- max(dt$lane)
  mid <- nl - dt$lane + 0.5
  h <- 0.45 * abs(v) / clamp
  base <- ifelse(v >= 0, mid, mid - h)
  category <- ifelse(v >= 0, "excess", "deficit")
  region <- ex$meta$region_levels[dt$region]
  hover <- sprintf("%s<br>%s window %d-%d nt<br>log2 O/E = %.2f, O - E = %s<br>O = %s, E = %s%s",
                   dt$label, region, dt$start, dt$end, r$log2oe,
                   format(round(r$diff), big.mark = ",", trim = TRUE),
                   format(round(dt$O), big.mark = ",", trim = TRUE), format(round(dt$E), big.mark = ",", trim = TRUE),
                   ifelse(abs(r$log2oe) > clamp, sprintf(" (bar clamped at %s)", clamp), ""))
  traces <- explain_bar_traces(dt, category, c(excess = "#d6604d", deficit = "#4393c3"), h, base, hover,
                               customdata = explain_window_customdata(dt))
  zero <- lapply(seq_len(nl), function(k) list(
    type = "scatter", mode = "lines", x = I(range(c(dt$x0, dt$x1))), y = I(c(k - 0.5, k - 0.5)),
    line = list(color = "#888888", width = 1), hoverinfo = "skip", showlegend = FALSE,
    xaxis = "x", yaxis = "y"))
  explain_panel(c(zero, traces), display_range, "O/E", c(0, nl))
}

#' Evidence of one window (R5-04): plain list, from one windows.fst row and store meta.
#' @param w one-row table of windows.fst (start, end, region, status, type, O, E, usable_frac,
#'   status_all, type_all, O_all, E_all, note, terms)
#' @noRd
explain_window_evidence <- function(w, meta, tx, gene = NA_character_) {
  lv <- function(levels, i) if (is.null(i) || !length(i) || is.na(i) || is.null(levels)) NA_character_ else levels[i]
  status <- lv(meta$status_levels, w$status)
  status_all <- lv(meta$status_levels, w$status_all)
  r <- explain_window_residual(w$O, w$E)
  rep <- explain_window_replication(status, status_all)
  terms <- explain_decode_terms(w$terms, meta$term_levels)
  list(transcript = tx, gene = gene, region = lv(meta$region_levels, w$region),
       start = w$start, end = w$end, status = status, type = lv(meta$type_levels, w$type),
       O = w$O, E = w$E, log2oe = r$log2oe, O_minus_E = r$diff,
       usable_frac = w$usable_frac %||% NA_real_,
       terms = if (nzchar(terms)) terms else "none",
       note = lv(meta$note_levels, w$note %||% NA_integer_),
       status_all = status_all, type_all = lv(meta$type_levels, w$type_all %||% NA_integer_),
       O_all = w$O_all %||% NA_real_, E_all = w$E_all %||% NA_real_,
       replication = rep$label, replication_detail = rep$detail, replication_limit = rep$limit,
       store_version = meta$version %||% "unknown")
}

#' Look up a clicked window in the store (NULL when not found).
#' @noRd
explain_window_lookup <- function(store, tx, start) {
  d <- explain_store_tx(store, tx)
  if (is.null(d) || is.null(d$windows)) return(NULL)
  st <- as.integer(start)
  w <- d$windows[which(d$windows[["start"]] == st)]
  if (nrow(w) != 1L) return(NULL)
  explain_window_evidence(w, store$meta, tx, gene = as.character(d$tx$gene))
}

#' Card UI of a window's evidence.
#' @noRd
explain_window_card_ui <- function(ev) {
  num <- function(x, d = 0) if (is.null(x) || is.na(x)) "NA" else format(round(x, d), big.mark = ",", trim = TRUE)
  row <- function(k, v) tags$tr(tags$th(style = "padding-right:12px;font-weight:600;", k), tags$td(v))
  tags$div(class = "explain-window-card",
    tags$table(class = "table table-condensed", style = "font-size:13px;",
      tags$tbody(
        row("Window", sprintf("%s (%s), %s %d-%d nt", ev$gene, ev$transcript, ev$region, ev$start, ev$end)),
        row("Status", tags$b(ev$status)),
        row("Type", ev$type %|NA|% "none"),
        row("Observed O", num(ev$O)), row("Expected E", num(ev$E)),
        row("O/E", sprintf("%.2f (log2 O/E %.2f; O - E = %s)", (ev$O + 1) / (ev$E + 1), ev$log2oe, num(ev$O_minus_E))),
        row("Usable fraction", num(ev$usable_frac, 2)),
        row("E terms applied", ev$terms),
        row("Notes (isoform / CAGE)", ev$note %|NA|% "none"),
        row("All-mapper track", sprintf("%s; O = %s, E = %s", ev$status_all %|NA|% "NA", num(ev$O_all), num(ev$E_all))),
        row("One study vs recurrent", tags$span(tags$b(ev$replication), tags$br(), ev$replication_detail)))),
    tags$p(class = "text-muted", style = "font-size:12px;", ev$replication_limit, " Replication halves: not in this store."),
    tags$p(class = "text-muted", style = "font-size:12px;",
           "Status is the model's attribution (store ", ev$store_version, "), not a proven mechanism.",
           " O and E are atlas totals (unique mappers), not the tracks shown above."))
}

`%|NA|%` <- function(a, b) if (is.null(a) || !length(a) || is.na(a)) b else a

#' Export table of the visible windows (R5-09).
#' @noRd
explain_export_table <- function(ex) {
  w <- ex$windows
  if (is.null(w) || !nrow(w)) return(data.frame())
  meta <- ex$meta
  status <- meta$status_levels[w$status]
  status_all <- meta$status_levels[w$status_all]
  r <- explain_window_residual(w$O, w$E)
  note <- if (!is.null(w$note) && !is.null(meta$note_levels)) meta$note_levels[w$note] else NA_character_
  data.frame(gene = w$gene, transcript = w$tx_id, region = meta$region_levels[w$region],
             tx_start = w$start, tx_end = w$end, view_x0 = w$x0, view_x1 = w$x1,
             status = status, type = meta$type_levels[w$type],
             O = w$O, E = w$E, log2_O_over_E = round(r$log2oe, 4), O_minus_E = round(r$diff, 2),
             usable_frac = w$usable_frac, E_terms = explain_decode_terms(w$terms, meta$term_levels),
             note = note, status_all_mappers = status_all, O_all = w$O_all, E_all = w$E_all,
             replication = explain_window_replication(status, status_all)$label,
             stringsAsFactors = FALSE)
}

#' Manifest header lines ("# key: value") of an explainability export.
#' @param link share link of the view (never contains an access code)
#' @noRd
explain_export_manifest <- function(ex, link = NA_character_, time = Sys.time()) {
  meta <- ex$meta
  f <- explain_fit_info(meta)
  obs <- ex$observed %||% list()
  mapper <- if (isTRUE(obs$dual)) "unique + all mappers" else if (isTRUE(obs$unique)) "unique mappers" else "all mappers"
  tx <- unique(ex$windows$tx_id)
  # links never carry an access code (only the view); drop any unlock-like parameter defensively
  link <- if (length(link) && !is.na(link[1])) gsub("([?&])(experimental|unlock|code)[^&]*", "\\1", link[1]) else "NA"
  kv <- c(
    "RiboCrypt explainability export" = "",
    "exported" = format(time, "%Y-%m-%d %H:%M:%S UTC", tz = "UTC"),
    "store version" = f$version, "store built" = meta$built %||% "NA",
    "organism" = meta$organism %||% "NA", "annotation" = f$annotation,
    "transcripts" = paste(tx, collapse = ";"),
    "layers" = paste(ex$layers %||% character(), collapse = ";"),
    "E fitting cohort" = paste0(f$cohort, ", ", f$mapper),
    "observed cohort" = paste0(obs$study %||% "NA", " (", obs$n_libraries %||% "NA", " libraries), ", mapper),
    "rows" = "one per visible window; O/E are store (atlas) totals, not the shown tracks",
    "replication" = explain_replication_limit(),
    "link" = link)
  paste0("# ", names(kv), ifelse(nzchar(kv), paste0(": ", kv), ""))
}

#' CSV text of an export: manifest header lines + table.
#' @noRd
explain_export_csv <- function(ex, link = NA_character_, time = Sys.time()) {
  tab <- explain_export_table(ex)
  con <- textConnection("body", "w", local = TRUE)
  utils::write.csv(tab, con, row.names = FALSE)
  close(con)
  c(explain_export_manifest(ex, link, time), body)
}

#' Export button + click hook (rendered only inside the gated explain settings).
#' The hook sends the clicked window payload of explain bars to input$explain_window_click.
#' @noRd
explain_export_ui <- function(ns) {
  plot_id <- ns("c")
  tagList(
    downloadButton(ns("explain_export"), "Export explainability (CSV + manifest)", class = "btn-xs"),
    tags$script(HTML(sprintf(
      "(function(){if(window.rcExplainClickHooked_%1$s)return;window.rcExplainClickHooked_%1$s=true;
       $(document).on('plotly_click','#%2$s',function(e,d){
         if(!d||!d.points||!d.points.length)return;var c=d.points[0].customdata;
         if(typeof c==='string'&&c.indexOf('rcexplain|')===0)
           Shiny.setInputValue('%3$s',c,{priority:'event'});});})();",
      gsub("[^A-Za-z0-9_]", "_", plot_id), plot_id, ns("explain_window_click")))))
}

#' Server: window evidence card on click (R5-04) and export download (R5-09). Data only when unlocked.
#' @param bottom_panel reactive bottom panel (carries explain_data)
#' @noRd
explain_window_server <- function(input, output, session, bottom_panel) {
  shiny::observeEvent(input$explain_window_click, {
    if (!experimental_feature_enabled(session, "explain")) return()
    hit <- explain_window_click_parse(input$explain_window_click)
    if (is.null(hit)) return()
    ex <- tryCatch(bottom_panel()$explain_data, error = function(e) NULL)
    dir <- ex$store_dir %||% explain_store_dir()
    store <- tryCatch(explain_store_open(dir), error = function(e) NULL)
    ev <- if (!is.null(store)) explain_window_lookup(store, hit$tx, hit$start)
    if (is.null(ev)) {
      shiny::showNotification("Explainability: window not found in the store.", type = "warning")
      return()
    }
    shiny::showModal(shiny::modalDialog(explain_window_card_ui(ev), title = "Window evidence",
                                        easyClose = TRUE, size = "m", footer = shiny::modalButton("Close")))
  }, ignoreInit = TRUE)
  output$explain_export <- shiny::downloadHandler(
    filename = function() {
      ex <- tryCatch(bottom_panel()$explain_data, error = function(e) NULL)
      paste0("explainability_", paste(unique(ex$windows$gene %||% "view"), collapse = "_"), "_",
             ex$store_version %||% "store", ".csv")
    },
    content = function(file) {
      if (!experimental_feature_enabled(session, "explain")) {
        writeLines("# Explainability is locked in this session.", file)
        return()
      }
      ex <- tryCatch(bottom_panel()$explain_data, error = function(e) NULL)
      if (is.null(ex) || is.null(ex$windows) || !nrow(ex$windows)) {
        writeLines("# No explainability windows in the current view (turn on Window status or Residual and Update plot).", file)
        return()
      }
      link <- tryCatch(clipboard_url_text(input, session, mode = "browser"), error = function(e) NA_character_)
      writeLines(explain_export_csv(ex, link), file)
    })
  invisible(NULL)
}
