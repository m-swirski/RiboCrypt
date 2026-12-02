# Server-side split of the speed budget: one Rprof file per page x device of a cold app process
# (written by the launcher when RC_V2_RPROF is set: Rprof(file, interval = 0.02, event = "elapsed",
# filter.callframes = TRUE) just before runApp(); tests/manual/speed_budget.cjs --rprof-dir passes the path).
#
#   Rscript tests/manual/speed_budget_profile.R <rprof dir> [out.csv]
#
# Columns (seconds of the R process while it was not idle in the event loop, cold session + warm sessions
# of that page): busy_s; page_html_s (rendering the page for GET /, readiness probes included); jit_s (byte-compiling
# functions on first use: cold process only); data_load_s (fst / rds / csv /
# experiment / fasta readers on the stack); plot_build_s (plotly / DT builders); serialise_s (JSON,
# base64, compression); compute_s (everything else); top = the five RiboCrypt / package functions
# with most inclusive time.
args <- commandArgs(TRUE)
dir <- args[1]; out <- if (length(args) > 1) args[2] else file.path(dir, "server_split.csv")
framework <- c("shiny::runApp", "serviceApp", "service", "run_now", "execCallbacks", "<Anonymous>", "func", "FUN", "lapply",
  "tryCatch", "tryCatchList", "tryCatchOne", "doTryCatch", "withCallingHandlers", "do.call", "eval", "force", "f", "fn",
  "..stacktraceon..", "..stacktraceoff..", "captureStackTraces", "promises::with_promise_domain", "domain$wrapSync",
  "withReactiveDomain", "contextFunc", "env$runWith", "ctx$run", "run", "flushReact", "ctx$executeFlushCallbacks",
  "flushCallback", "handler", "withVisible", "hybrid_chain", "do", "Reduce", "shinyCallingHandlers", "observe", "valueFunc",
  "self$.updateValue", "renderFunc", "isolate", "h", "messageHandler", "$", "vapply", "sapply", "mapply", "Map",
  "flushPendingSessions", "private$flush", "timerCallbacks$executeElapsed", "takeElapsed", ".func", "server", "module",
  "callModule", "moduleServer", "shiny::moduleServer", "initialize", "orig", "compute", "rookCall", "handlers$invoke",
  "cachedReactiveValueFunc", "<reactive:cachedReactive(.)>", "eventFunc", "handleEvent", "shiny::isolate", "attempt",
  "[", "[[", "<-", "unlist", "paste", "paste0", "local", "suppressWarnings", "suppressMessages", "try", "stopifnot",
  "standardGeneric", ".local", "withProgress", "shiny::withProgress", "generatedFn", "shinyRenderWidget", "renderUI",
  "origRenderFunc", "hook", "userFunc", "user_fn", "(function", "with", "with.default", "eval_tidy", "rlang::eval_tidy",
  "", "::", "exprFunc", "htmlwidgets", "widgetFunc", "eventReactiveValueFunc", "renderWidget", "transform", "func()", "gc",
  "%>%", "bindEvent", "bindCache", "observeEvent", "shiny::observeEvent", "reactive", "shiny::reactive", "Observer$new",
  "Context$new", "installExprFunction", "exprToFunction", "as.list", "c", "if", "{", "(", "is.null", "length", "names")
pattern <- list(
  page_html = "^(renderPage|renderDocument)$",
  jit = "^(cmpfun|compiler:::tryCmpfun)$",
  serialise = "^(toJSON|to_JSON|asJSON|megabrowser_widget_json|megabrowser_matrix_base64|megabrowser_matrix_js|rc_plotly_slim_json|base64_enc|memCompress|rc_matrix_ref|toJSON2|createPayload|jsonlite::toJSON|sendCustomMessage|session\\$sendCustomMessage)$",
  data_load = "^(read_fst|fst::read_fst|fstretrieve|read.fst|fread|data.table::fread|readRDS|read_RDSQS|qread|qs_read|read.experiment|ORFik::read.experiment|rc_read_experiment|load_collection|loadRegion|loadTxdb|fimport|read.csv|utils::read.csv|Sys.glob|file.exists|file.mtime|file.info|list.files|\\.coverage_fst_read_multirange|coverage_fst|import.ofst|getSeq|Biostrings::getSeq|scanFa|qc_cached_read|load_data_internal|translon_ti_read_product|countTable|loadDb)$",
  plot_build = "^(plot_ly|plotly::plot_ly|plotly_build|plotly_build.plotly|subplot|plotly::subplot|ggplotly|add_trace|add_lines|add_bars|layout|layout.plotly|plotly::layout|datatable|DT::datatable|config|style|plotly::style|ggplot_build|multiOmicsPlot_bottom_panels|multiOmicsPlot_complete_plot)$")
split_rprof <- function(file) {
  l <- readLines(file, warn = FALSE)
  iv <- as.numeric(sub("sample.interval=", "", l[1])) / 1e6
  l <- l[-1]; l <- l[!startsWith(l, "#")]
  st <- lapply(strsplit(l, " ", fixed = TRUE), function(x) gsub('"', "", x, fixed = TRUE))   # leaf first
  idle <- vapply(st, function(x) !length(x) || all(x %in% c("execCallbacks", "run_now", "service", "serviceApp", "shiny::runApp", "Sys.sleep")), logical(1))
  st <- st[!idle]
  kind <- vapply(st, function(x) { for (k in names(pattern)) if (any(grepl(pattern[[k]], x))) return(k); "compute" }, character(1))
  tab <- table(factor(kind, levels = c(names(pattern), "compute"))) * iv
  inc <- sort(table(unlist(lapply(st[!kind %in% c("page_html", "jit")], unique))), decreasing = TRUE) * iv
  inc <- inc[!names(inc) %in% framework & !grepl("^(<observer|<reactive|output\\$|private\\$|self\\$|ctx\\$|shinysession\\$)", names(inc))]
  top <- utils::head(inc, 5)
  data.frame(busy_s = length(st) * iv, page_html_s = tab[["page_html"]], jit_s = tab[["jit"]], data_load_s = tab[["data_load"]],
             plot_build_s = tab[["plot_build"]], serialise_s = tab[["serialise"]], compute_s = tab[["compute"]],
             top = paste(sprintf("%s %.1f", names(top), as.numeric(top)), collapse = "; "))
}
files <- list.files(dir, pattern = "\\.rprof$", full.names = TRUE)
res <- do.call(rbind, lapply(files, function(f) {
  id <- sub("\\.rprof$", "", basename(f))
  cbind(page = sub("_(desktop|phone)$", "", id), mode = sub("^.*_", "", id), split_rprof(f))
}))
num <- vapply(res, is.numeric, logical(1)); res[num] <- lapply(res[num], round, 2)
utils::write.csv(res, out, row.names = FALSE)
print(res[, 1:9], row.names = FALSE)
cat("written:", out, "\n")
