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
      } else list(request = rc_view_request("single_locus", locus = list(id = g$value[1], gene = g$label[1]),
                                            target = "browser"), message = NULL)
    })
}

#' Search box UI (for the navbar)
#' @param id module id
#' @param placeholder character
#' @keywords internal
app_search_ui <- function(id, placeholder = "Gene, translon, study or Run") {
  ns <- shiny::NS(id)
  tags$div(
    class = "rc-app-search", role = "search", style = "position:relative; width:190px; margin-left:auto;",
    tags$div(class = "input-group input-group-sm",
             tags$input(id = ns("query"), type = "search", class = "form-control", placeholder = placeholder,
                        autocomplete = "off", `aria-label` = "Search the app", spellcheck = "false"),
             tags$button(id = ns("go"), type = "button", class = "btn btn-primary", title = "Search",
                         `aria-label` = "Search", shiny::icon("magnifying-glass"))),
    tags$div(id = ns("suggest_box"), class = "dropdown-menu rc-app-search-suggest",
             style = "width:100%; max-height:300px; overflow-y:auto;",
             shiny::uiOutput(ns("suggest"), inline = FALSE)),
    tags$script(shiny::HTML(sprintf(app_search_js(), ns("query"), ns("go"), ns("suggest_box"),
                                    ns("submit"), ns("pick"))))
  )
}

#' Client glue: Enter / button submit, suggestion list open / close / pick (no dependency)
#' @keywords internal
app_search_js <- function() {
  "(function(){
  var q = document.getElementById('%1$s'), go = document.getElementById('%2$s'),
      box = document.getElementById('%3$s');
  if (!q) return;
  function send(v){ if (window.Shiny && v && v.trim().length) Shiny.setInputValue('%4$s', v.trim(), {priority:'event'});
                    box.classList.remove('show'); }
  q.addEventListener('keydown', function(e){
    if (e.key === 'Enter') { e.preventDefault(); send(q.value); }
    if (e.key === 'Escape') box.classList.remove('show');
    if (e.key === 'ArrowDown') { var f = box.querySelector('.dropdown-item'); if (f) { e.preventDefault(); f.focus(); } }
  });
  q.addEventListener('input', function(){ if (q.value.trim().length >= 2) box.classList.add('show'); else box.classList.remove('show'); });
  go.addEventListener('click', function(){ send(q.value); });
  box.addEventListener('click', function(e){
    var it = e.target.closest('.dropdown-item'); if (!it) return;
    q.value = it.getAttribute('data-label');
    if (window.Shiny) Shiny.setInputValue('%5$s', it.getAttribute('data-value'), {priority:'event'});
    box.classList.remove('show');
  });
  document.addEventListener('click', function(e){ if (!e.target.closest('.rc-app-search')) box.classList.remove('show'); });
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
#' @return list(view_request = reactive(rc_view_request or NULL))
#' @keywords internal
app_search_server <- function(id, all_exp, metadata, gene_index = NULL, collection = shiny::reactive(NULL)) {
  shiny::moduleServer(id, function(input, output, session) {
    genes <- shiny::reactive(app_search_gene_table(if (shiny::is.reactive(gene_index)) gene_index() else gene_index))
    organism <- function() {
      df <- collection()
      if (is.null(df)) NULL else as.character(BiocGenerics::organism(df))
    }
    query <- shiny::debounce(shiny::reactive(input$query), 250)
    output$suggest <- shiny::renderUI({
      q <- query()
      shiny::req(is.character(q), nchar(trimws(q)) >= 2L)
      # gene list only for gene-like queries (it is the app's already loaded reactive)
      hit <- app_search_classify(q)
      s <- app_search_suggestions(q, if (hit$type %in% c("gene", "ensembl")) genes(), metadata)
      if (!nrow(s)) return(tags$span(class = "dropdown-item-text text-muted small", "No suggestions; press Enter"))
      lapply(seq_len(nrow(s)), function(i) tags$button(
        type = "button", class = "dropdown-item small", `data-value` = s$value[i], `data-label` = s$label[i],
        tags$span(class = "badge bg-light text-dark me-1", s$type[i]), s$label[i]))
    })
    view_request <- shiny::reactiveVal(NULL)
    run_query <- function(q) {
      hit <- app_search_classify(q)
      res <- app_search_request(q, if (hit$type %in% c("gene", "ensembl")) genes(), metadata, organism(),
                                experiments = all_exp$name)
      if (is.null(res$request)) {
        shiny::showNotification(res$message, type = "warning", duration = 4)
      } else view_request(res$request)
    }
    shiny::observeEvent(input$submit, run_query(input$submit))
    shiny::observeEvent(input$pick, run_query(input$pick))
    list(view_request = shiny::reactive(view_request()))
  })
}
