# App search box (navbar, right): one text input for a gene symbol / Ensembl id, a translon id, a
# study (GSE / PRJNA / SRP ...) or a Run (SRR / ERR / DRR). The query is classified by a pure
# function, resolved against tables the app already holds (gene list of the active collection,
# sample metadata) and turned into an rc_view_request: gene -> track browser at the gene, translon
# -> translon card, study -> Data -> Studies, Run -> QC -> Library. Nothing large is loaded at app
# start: the gene list is the app's existing reactive, read only when a query needs it.

#' Classify a search query by its syntax
#'
#' @param query character, one query
#' @return list(type = "run" / "study" / "translon" / "ensembl" / "gene" / "empty" / "invalid",
#'  value = normalised query, kind = study kind ("geo", "bioproject", "sra") or NULL)
#' @keywords internal
app_search_classify <- function(query) {
  q <- trimws(as.character(query %||% "")[1])
  if (is.na(q) || !nzchar(q)) return(list(type = "empty", value = ""))
  u <- toupper(q)
  if (grepl("^(SRR|ERR|DRR)[0-9]{4,}$", u)) return(list(type = "run", value = u))
  if (grepl("^GSE[0-9]+$", u)) return(list(type = "study", value = u, kind = "geo"))
  if (grepl("^PRJ(NA|EB|DB|DA|EA)?[0-9]+$", u)) return(list(type = "study", value = u, kind = "bioproject"))
  if (grepl("^(SRP|ERP|DRP)[0-9]+$", u)) return(list(type = "study", value = u, kind = "sra"))
  if (grepl(translon_name_regex(), u, perl = TRUE) || grepl("^PEP[0-9]+$", u))
    return(list(type = "translon", value = if (startsWith(u, "PEP")) tolower(u) else u))
  if (grepl("^ENS[A-Z]*[GT][0-9]{6,}(\\.[0-9]+)?$", u)) return(list(type = "ensembl", value = sub("\\.[0-9]+$", "", u)))
  if (grepl("^[A-Za-z0-9][A-Za-z0-9._:()/-]{0,39}$", q)) return(list(type = "gene", value = q))
  list(type = "invalid", value = q)
}

#' Search table of the app gene list
#'
#' Splits the labels ("SYMBOL-GENEID", or "GENEID" without symbol) and adds upper-case keys, once per
#' gene list (the server keeps it in a reactive: about 1 s for the 250k human transcripts).
#' @param gene_index data.table(value = transcript id, label) (get_gene_name_categories()), or an
#'  already prepared table (returned as is)
#' @return data.table(value, label, symbol, gene_id, key_tx, key_gene, key_symbol, key_label)
#' @keywords internal
app_search_gene_table <- function(gene_index) {
  if (!is.null(gene_index) && "key_symbol" %in% colnames(gene_index)) return(gene_index)
  # app-level memo: every session built this table on its first search (~0.55 s for the human gene list, the
  # navbar suggestions waited 1.3 s); the key is a hash of the index columns (~20 ms)
  if (!is.null(gene_index) && nrow(gene_index) > 1000L)
    return(rc_app_memo(rlang::hash(list(gene_index$value, gene_index$label)),
                       app_search_gene_table_build(gene_index), store = "search_genes", max_n = 8L))
  app_search_gene_table_build(gene_index)
}

#' @rdname app_search_gene_table
#' @keywords internal
app_search_gene_table_build <- function(gene_index) {
  if (is.null(gene_index) || !nrow(gene_index)) {
    e <- character()
    return(data.table(value = e, label = e, symbol = e, gene_id = e, key_tx = e, key_gene = e,
                      key_symbol = e, key_label = e))
  }
  label <- as.character(gene_index$label)
  value <- as.character(gene_index$value)
  has_sym <- grepl("-", label, fixed = TRUE)
  symbol <- ifelse(has_sym, sub("-[^-]*$", "", label), "")
  gene_id <- sub("\\.[0-9]+$", "", sub("^.*-", "", label))
  data.table(value = value, label = label, symbol = symbol, gene_id = gene_id,
             key_tx = toupper(sub("\\.[0-9]+$", "", value)), key_gene = toupper(gene_id),
             key_symbol = toupper(symbol), key_label = toupper(label))
}

#' Genes matching a query, best first
#'
#' Exact transcript id, gene id or symbol (case-insensitive) rank first, then symbol prefixes.
#' One row per gene label (its first transcript, the browser's default isoform).
#' @param query character
#' @param gene_index data.table(value, label) or app_search_gene_table() output
#' @param n integer, maximum rows
#' @return data.table(value, label, symbol, gene_id, exact)
#' @keywords internal
app_search_gene_matches <- function(query, gene_index, n = 8L) {
  g <- app_search_gene_table(gene_index)
  q <- toupper(sub("\\.[0-9]+$", "", trimws(query)))
  cols <- c("value", "label", "symbol", "gene_id")
  if (!nrow(g) || !nzchar(q)) return(g[0, ..cols][, exact := logical()])
  exact <- g$key_tx == q | g$key_gene == q | g$key_symbol == q | g$key_label == q
  prefix <- !exact & nchar(q) >= 2L & startsWith(g$key_symbol, q)
  keep <- which(exact | prefix)
  hit <- g[keep, ..cols]
  hit[, exact := exact[keep]]
  hit <- hit[!duplicated(label)]
  hit <- hit[order(!exact, nchar(symbol), symbol)]
  head(hit, n)
}

#' Metadata columns that hold study accessions, in lookup order
#' @keywords internal
app_search_study_columns <- function() c("study_accession", "BioProject", "SRAStudy")

#' Rows of the sample metadata for a Run or a study
#' @param hit app_search_classify() output (type run or study)
#' @param metadata data.table with Run and study columns
#' @return data.table subset (possibly empty)
#' @keywords internal
app_search_metadata_rows <- function(hit, metadata) {
  if (is.null(metadata) || !nrow(metadata)) return(data.table())
  if (identical(hit$type, "run")) return(metadata[toupper(metadata$Run) == hit$value])
  cols <- intersect(app_search_study_columns(), colnames(metadata))
  keep <- Reduce(`|`, lapply(cols, function(cl) toupper(as.character(metadata[[cl]])) %in% hit$value),
                 rep(FALSE, nrow(metadata)))
  metadata[keep]
}

#' Suggestions for a partial query (genes, Runs, studies)
#'
#' @param query character
#' @param gene_index data.table(value, label) or NULL
#' @param metadata sample metadata or NULL
#' @param n integer, maximum suggestions
#' @return data.table(type, value, label): value is the text that is searched when picked
#' @keywords internal
app_search_suggestions <- function(query, gene_index = NULL, metadata = NULL, n = 8L) {
  out <- data.table(type = character(), value = character(), label = character())
  q <- trimws(as.character(query %||% "")[1])
  if (is.na(q) || nchar(q) < 2L) return(out)
  hit <- app_search_classify(q)
  u <- toupper(q)
  if (hit$type %in% c("translon", "invalid")) {
    return(if (hit$type == "translon") data.table(type = "translon", value = hit$value,
                                                  label = paste("Translon", hit$value)) else out)
  }
  if (!is.null(metadata) && nrow(metadata) && grepl("^(SRR|ERR|DRR|GSE|PRJ|SRP|ERP|DRP)", u)) {
    if (grepl("^(SRR|ERR|DRR)", u)) {
      runs <- unique(metadata$Run[startsWith(toupper(metadata$Run), u)])
      out <- rbind(out, data.table(type = "run", value = head(runs, n), label = paste("Run", head(runs, n))))
    } else {
      cols <- intersect(app_search_study_columns(), colnames(metadata))
      st <- unique(unlist(lapply(cols, function(cl) {
        v <- unique(as.character(metadata[[cl]])); v[!is.na(v) & startsWith(toupper(v), u)]
      })))
      out <- rbind(out, data.table(type = "study", value = head(st, n), label = paste("Study", head(st, n))))
    }
    return(head(out, n))
  }
  g <- app_search_gene_matches(q, gene_index, n)
  if (nrow(g)) out <- rbind(out, data.table(type = "gene", value = g$value,
                                            label = ifelse(nzchar(g$symbol), paste0(g$symbol, " (", g$gene_id, ")"), g$gene_id)))
  head(out, n)
}

#' Turn a query into a view request
#'
#' @param query character
#' @param gene_index data.table(value, label) of the active collection, or NULL
#' @param metadata sample metadata (Run, study columns, ScientificName) or NULL
#' @param organism character, organism of the active collection (translon requests) or NULL
#' @param experiments character, experiment names ("<study>-<organism>"): studies with their own
#'  experiment are found also when the sample metadata lacks them
#' @return list(request = rc_view_request or NULL, message = text shown when nothing was found)
#' @keywords internal
app_search_request <- function(query, gene_index = NULL, metadata = NULL, organism = NULL,
                               experiments = NULL) {
  hit <- app_search_classify(query)
  none <- function(msg) list(request = NULL, message = msg)
  first_organism <- function(rows) {
    if (!"ScientificName" %in% colnames(rows) || !nrow(rows)) return(organism)
    as.character(rows$ScientificName[1])
  }
  switch(hit$type,
    empty = none("Type a gene, translon, study or Run."),
    invalid = none(paste0("Not a gene, translon, study or Run: '", hit$value, "'")),
    run = {
      rows <- app_search_metadata_rows(hit, metadata)
      if (!nrow(rows)) none(paste("Run", hit$value, "is not in this app's samples."))
      else list(request = rc_view_request("qc", run = hit$value, organism = first_organism(rows)), message = NULL)
    },
    study = {
      rows <- app_search_metadata_rows(hit, metadata)
      if (!nrow(rows) && !any(startsWith(toupper(as.character(experiments)), paste0(hit$value, "-")))) {
        none(paste("Study", hit$value, "is not in this app's samples."))
      }
      else list(request = rc_view_request("data", study = hit$value, organism = first_organism(rows)), message = NULL)
    },
    translon = list(request = rc_view_request("translons", translon = hit$value, organism = organism), message = NULL),
    {
      g <- app_search_gene_matches(hit$value, gene_index, n = 1L)
      if (!nrow(g) || !isTRUE(g$exact[1])) {
        none(if (is.null(gene_index)) "Open a collection (Select) to search genes."
             else paste0("Gene '", hit$value, "' not found", if (!is.null(organism)) paste(" in", organism), "."))
      } else list(request = app_search_gene_request(g$value[1], g$label[1]), message = NULL)
    })
}

#' Page a searched gene opens (Håkon 2026-12-02: the lead decides; phase 4)
#'
#' The gene card: a typed gene is a question about the gene (is it expressed / translated, where, in which
#' libraries), which the card answers for the whole atlas from one stored row per library, and its buttons
#' open the locus in Tracks / Heatmap / Translons. `options(RiboCrypt.search_gene_target = "single_locus")`
#' restores the phase 3 jump to the track view.
#' @return "gene_card" or "single_locus"
#' @keywords internal
app_search_gene_target <- function() {
  x <- getOption("RiboCrypt.search_gene_target", "gene_card")
  if (identical(x, "single_locus")) "single_locus" else "gene_card"
}

#' View request of a searched gene (transcript id `tx`, app gene label "SYMBOL-geneid")
#' @keywords internal
app_search_gene_request <- function(tx, label, target = app_search_gene_target()) {
  locus <- list(id = tx, gene = label)
  if (identical(target, "single_locus")) rc_view_request("single_locus", locus = locus, target = "browser")
  else rc_view_request("gene_card", locus = locus)
}

#' Example queries shown in the placeholder of the Home search and after a miss
#' @keywords internal
app_search_examples <- function() c("ATF4", "ENSG00000128272", "pep1", "PRJNA727298", "SRR14421803")

#' Badge text and target page of a result type
#' @param type character, "gene" / "translon" / "study" / "run"
#' @return data.frame(type, badge, target)
#' @keywords internal
app_search_type_info <- function(type = c("gene", "translon", "study", "run")) {
  info <- data.frame(type = c("gene", "translon", "study", "run"),
                     badge = c("Gene", "Translon", "Study", "Run"),
                     target = c(if (identical(app_search_gene_target(), "gene_card")) "Gene card" else "Single locus",
                                "Translons", "Data", "QC"), stringsAsFactors = FALSE)
  info[match(type, info$type), , drop = FALSE]
}

#' Suggestions as a list for the client (type badge + target page per item)
#' @param s data.table(type, value, label) from app_search_suggestions()
#' @return list of list(type, badge, target, value, label)
#' @keywords internal
app_search_suggestion_items <- function(s) {
  if (is.null(s) || !nrow(s)) return(list())
  info <- app_search_type_info(s$type)
  label <- sub("^(Run|Study|Translon) ", "", s$label)
  lapply(seq_len(nrow(s)), function(i) list(type = s$type[i], badge = info$badge[i], target = info$target[i],
                                            value = s$value[i], label = label[i]))
}

#' Text shown under the box when a query finds nothing
#' @param query character, the query as typed
#' @param reason character or NULL, the specific message of app_search_request()
#' @return list(text, reason, examples)
#' @keywords internal
app_search_miss <- function(query, reason = NULL) {
  q <- substr(trimws(as.character(query %||% "")[1]), 1L, 40L)
  list(text = paste0("Nothing found for '", q, "'."), reason = reason, examples = app_search_examples())
}

#' Search box UI
#'
#' One search module, several placements: the context bar (default instance) and the Home hero
#' (`instance = "home"`). Every placement sends to the same Shiny inputs of the module (`submit`,
#' `typed`), so there is one server and one result path.
#' @param id module id
#' @param placeholder character
#' @param instance NULL (the bar) or a short name of another placement ("home")
#' @param class extra CSS class of the wrapper
#' @keywords internal
app_search_ui <- function(id, placeholder = "Gene, translon, study or Run", instance = NULL, class = NULL) {
  ns <- shiny::NS(id)
  sfx <- if (is.null(instance)) "" else paste0("_", instance)
  inst <- instance %||% "bar"
  cfg <- list(inst = inst, query = ns(paste0("query", sfx)), go = ns(paste0("go", sfx)),
              box = ns(paste0("suggest_box", sfx)), submit = ns("submit"), typed = ns("typed"))
  tags$div(
    class = paste(c("rc-app-search", class), collapse = " "), role = "search", `data-rc-search` = inst,
    style = if (is.null(instance)) "position:relative; width:190px; margin-left:auto;" else "position:relative;",
    tags$div(class = if (is.null(instance)) "input-group input-group-sm" else "input-group",
             tags$input(id = cfg$query, type = "search", class = "form-control rc-app-search-input",
                        placeholder = placeholder, title = "Search a gene, translon, study or Run (press / to focus, Esc to clear)",
                        autocomplete = "off", `aria-label` = "Search the app", spellcheck = "false"),
             tags$button(id = cfg$go, type = "button", class = "btn btn-primary", title = "Search",
                         `aria-label` = "Search", shiny::icon("magnifying-glass"))),
    tags$div(id = cfg$box, class = "dropdown-menu rc-app-search-suggest", `aria-live` = "polite",
             style = "width:100%; min-width:260px; max-height:320px; overflow-y:auto; right:0; left:auto;"),
    tags$script(shiny::HTML(paste0(app_search_js(), "\nwindow.rcAppSearch.init(",
                                   jsonlite::toJSON(cfg, auto_unbox = TRUE), ");")))
  )
}

#' Client glue (no dependency): Enter / button submit, suggestions with type badges, inline miss
#' message with examples, text selected on focus (typing replaces the old query), cleared after a
#' jump, "/" focuses the visible box, Esc clears it. Shared by all placements (window.rcAppSearch).
#' @keywords internal
app_search_js <- function() {
  "(function(){
  if (window.rcAppSearch) return;
  var S = window.rcAppSearch = {inst: {}};
  function esc(s){ var d = document.createElement('div'); d.textContent = s == null ? '' : String(s); return d.innerHTML; }
  function closeAll(){ for (var k in S.inst) S.inst[k].box.classList.remove('show'); }
  S.init = function(c){
    var q = document.getElementById(c.query), go = document.getElementById(c.go), box = document.getElementById(c.box);
    if (!q || S.inst[c.inst]) return;
    var I = S.inst[c.inst] = {c: c, q: q, box: box}, timer = null, justFocused = false;
    I.send = function(v){ v = (v || '').trim(); if (!v || !window.Shiny) return;
      box.classList.remove('show'); clearTimeout(timer); I.submitted = v;
      Shiny.setInputValue(c.submit, {q: v, inst: c.inst, n: Date.now()}, {priority: 'event'}); };
    q.addEventListener('focus', function(){ justFocused = true; q.select(); });
    q.addEventListener('mouseup', function(e){ if (justFocused) { e.preventDefault(); justFocused = false; } });
    q.addEventListener('keydown', function(e){
      if (e.key === 'Enter') { e.preventDefault(); I.send(q.value); }
      if (e.key === 'Escape') { q.value = ''; box.classList.remove('show'); }
      if (e.key === 'ArrowDown') { var f = box.querySelector('.dropdown-item'); if (f) { e.preventDefault(); f.focus(); } }
    });
    q.addEventListener('input', function(){
      justFocused = false; clearTimeout(timer); I.submitted = null;
      var v = q.value.trim();
      if (v.length < 2) { box.classList.remove('show'); return; }
      timer = setTimeout(function(){ if (window.Shiny) Shiny.setInputValue(c.typed, {q: v, inst: c.inst, n: Date.now()}, {priority: 'event'}); }, 200);
    });
    go.addEventListener('click', function(){ I.send(q.value); });
    box.addEventListener('click', function(e){
      var it = e.target.closest('[data-value]'); if (!it) return;
      q.value = it.getAttribute('data-label') || it.getAttribute('data-value');
      I.send(it.getAttribute('data-value'));
    });
    box.addEventListener('keydown', function(e){
      var items = Array.prototype.slice.call(box.querySelectorAll('.dropdown-item')), i = items.indexOf(document.activeElement);
      if (e.key === 'ArrowDown' && i < items.length - 1) { e.preventDefault(); items[i + 1].focus(); }
      if (e.key === 'ArrowUp') { e.preventDefault(); if (i > 0) items[i - 1].focus(); else q.focus(); }
      if (e.key === 'Escape') { box.classList.remove('show'); q.focus(); }
    });
  };
  S.handle = function(m){
    var I = S.inst[m.inst]; if (!I && m.kind !== 'done') return;
    if (m.kind === 'done') { for (var k in S.inst) { S.inst[k].q.value = ''; S.inst[k].q.blur(); } closeAll(); return; }
    if (m.kind === 'suggest') {
      if (I.q.value.trim() !== m.q || I.submitted === m.q) return;  // an answer to an older text, or the text was submitted meanwhile
      var items = m.items || [];
      I.box.innerHTML = items.length ? items.map(function(it){
        return '<button type=\"button\" class=\"dropdown-item small rc-search-item\" data-value=\"' + esc(it.value) + '\" data-label=\"' + esc(it.label) + '\">' +
          '<span class=\"badge rc-search-badge rc-search-' + esc(it.type) + ' me-1\">' + esc(it.badge) + '</span>' + esc(it.label) +
          '<span class=\"rc-search-target text-muted ms-2\">\\u2192 ' + esc(it.target) + '</span></button>'; }).join('')
        : '<span class=\"dropdown-item-text text-muted small\">No suggestions; press Enter</span>';
      I.box.classList.add('show');
    }
    if (m.kind === 'miss') {
      I.box.innerHTML = '<div class=\"rc-search-miss dropdown-item-text small\" role=\"status\"><strong>' + esc(m.text) + '</strong>' +
        (m.reason ? ' <span class=\"text-muted\">' + esc(m.reason) + '</span>' : '') + '<div class=\"mt-1\">Try ' +
        (m.examples || []).map(function(x){ return '<button type=\"button\" class=\"btn btn-link btn-sm p-0 me-1 rc-search-example\" data-value=\"' + esc(x) + '\">' + esc(x) + '</button>'; }).join(' ') +
        '</div></div>';
      I.box.classList.add('show'); I.q.select();
    }
  };
  document.addEventListener('click', function(e){ if (!e.target.closest('.rc-app-search')) closeAll(); });
  document.addEventListener('keydown', function(e){
    if (e.key !== '/' || e.ctrlKey || e.metaKey || e.altKey) return;
    var t = e.target, tag = t && t.tagName;
    if (tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT' || (t && t.isContentEditable)) return;
    for (var k in S.inst) { var q = S.inst[k].q; if (q.offsetParent !== null) { e.preventDefault(); q.focus(); return; } }
  });
  function register(){ if (S.registered || !window.Shiny || !Shiny.addCustomMessageHandler) return;
    S.registered = true; Shiny.addCustomMessageHandler('rc-app-search', S.handle); }
  register(); if (window.jQuery) jQuery(document).on('shiny:connected', register);
  var css = document.createElement('style');
  css.textContent = '.rc-search-badge{background:var(--rc-surface,#f1f5f4);color:var(--rc-ink,#1f2d2b);border:1px solid var(--rc-border,#d8e0de);font-weight:600;min-width:4.6em}' +
    '.rc-search-gene{color:var(--rc-accent,#218477)}.rc-search-item{white-space:normal}.rc-search-target{font-size:.85em}' +
    '.rc-search-miss{white-space:normal;color:var(--rc-ink,#1f2d2b)}';
  document.head.appendChild(css);
})();"
}

#' Search box server
#'
#' @param id module id
#' @param all_exp data.table of experiments (list.experiments, column name): studies with their own
#'  experiment are found also when the sample metadata lacks them
#' @param metadata sample metadata (data.table with Run, study_accession / BioProject, ScientificName)
#' @param gene_index reactive returning data.table(value, label) of the active collection (the app's
#'  gene_name_list), or NULL
#' @param collection reactive returning the active collection (ORFik experiment) or NULL
#' @return list(view_request = reactive(rc_view_request or NULL), suggestions = reactive(last
#'  suggestion items), miss = reactive(last miss, NULL after a hit))
#' @keywords internal
app_search_server <- function(id, all_exp, metadata, gene_index = NULL, collection = shiny::reactive(NULL)) {
  shiny::moduleServer(id, function(input, output, session) {
    genes <- shiny::reactive(app_search_gene_table(if (shiny::is.reactive(gene_index)) gene_index() else gene_index))
    organism <- function() {
      df <- collection()
      if (is.null(df)) NULL else as.character(BiocGenerics::organism(df))
    }
    # inputs arrive as list(q, inst, n) from any placement (a plain string is accepted too)
    field <- function(x, f, default = NULL) if (is.list(x)) x[[f]] %||% default else if (f == "q") x else default
    reply <- function(inst, kind, ...) session$sendCustomMessage("rc-app-search", list(inst = inst, kind = kind, ...))
    suggestions <- shiny::reactiveVal(list())
    miss <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$typed, {
      q <- as.character(field(input$typed, "q", ""))[1]
      if (is.na(q) || nchar(trimws(q)) < 2L) return()
      # gene list only for gene-like queries (it is the app's already loaded reactive)
      hit <- app_search_classify(q)
      items <- app_search_suggestion_items(
        app_search_suggestions(q, if (hit$type %in% c("gene", "ensembl")) genes(), metadata))
      suggestions(items)
      reply(field(input$typed, "inst", "bar"), "suggest", q = trimws(q), items = items)
    })
    view_request <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$submit, {
      q <- as.character(field(input$submit, "q", ""))[1]
      inst <- field(input$submit, "inst", "bar")
      hit <- app_search_classify(q)
      res <- app_search_request(q, if (hit$type %in% c("gene", "ensembl")) genes(), metadata, organism(),
                                experiments = all_exp$name)
      if (is.null(res$request)) {
        m <- app_search_miss(q, res$message)
        miss(m)
        reply(inst, "miss", text = m$text, reason = m$reason, examples = as.list(m$examples))
      } else {
        miss(NULL)
        reply(inst, "done")  # every placement is cleared: the page (and the bar's gene chip) shows the result
        view_request(res$request)
      }
    })
    list(view_request = shiny::reactive(view_request()), suggestions = shiny::reactive(suggestions()),
         miss = shiny::reactive(miss()))
  })
}
