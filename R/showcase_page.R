# Showcase (phase 3, design_features/SPECS.md item 7; tab value "showcase"): cards that open a real
# view reproducing a published result in one click. A card is a row of inst/showcase/showcase.csv:
# what the claim is, what to look for, the paper, and the view as a share link built at render time
# from the sample metadata (so the number of studies stays true when the atlas grows).
#
# Selections of a card (column `subset`, JSON) are explicit, never a cross-study filter on CONDITION
# (free text per study):
#   {"type":"studies","label":"..","groups":{"<group>":[{"BioProject":"PRJNA..","CONDITION":["a","b"]}, ...]}}
#       each entry = one study and the exact labels (any metadata columns) of the libraries in the group
#   {"type":"filter","label":"..","split":"INHIBITOR","filters":{"INHIBITOR":["harr","chx"]},
#    "paired":true,"cap":3}
#       harmonised columns only (INHIBITOR, TISSUE, CELL_LINE, FRACTION); paired = only studies that
#       contain every group; cap = at most n libraries per study and group (first by Run)
# Private cards (access = "private") never live in the package: they are read from the file named by
# options(RiboCrypt.showcase_private) only in sessions unlocked for the "showcase_private" feature.

#' Columns of a showcase card table
#' @keywords internal
showcase_columns <- function() c("id", "title", "claim", "look_for", "level", "target", "organism", "collection", "locus",
                                 "locus_set", "anchor", "translon", "subset", "citation", "pmid", "access")

#' Harmonised metadata columns a "filter" selection may use across studies
#' @keywords internal
showcase_safe_filter_columns <- function() c("INHIBITOR", "TISSUE", "CELL_LINE", "FRACTION", "BioProject", "LIBRARYTYPE")

#' Read a showcase card file
#' @param path csv file
#' @param access "public" or "private": cards of the other class are dropped
#' @return data.table with showcase_columns()
#' @keywords internal
showcase_read <- function(path = system.file("showcase", "showcase.csv", package = "RiboCrypt"), access = "public") {
  showcase_read_impl(path, access)
}

#' @rdname showcase_read
#' @keywords internal
showcase_read_impl <- function(path, access = "public") {
  empty <- data.table::as.data.table(stats::setNames(rep(list(character()), length(showcase_columns())), showcase_columns()))
  if (!is.character(path) || length(path) != 1L || !nzchar(path) || !file.exists(path)) return(empty)
  # read.csv: quoted fields with doubled quotes (the JSON selections) are unescaped
  tab <- data.table::as.data.table(utils::read.csv(path, colClasses = "character", na.strings = character(), encoding = "UTF-8",
                                                   stringsAsFactors = FALSE, check.names = FALSE))
  for (cl in setdiff(showcase_columns(), names(tab))) tab[, (cl) := ""]
  tab <- tab[, showcase_columns(), with = FALSE]
  for (cl in names(tab)) data.table::set(tab, j = cl, value = { v <- tab[[cl]]; v[is.na(v)] <- ""; v })
  wanted <- access  # `access` is also a column
  tab[tab$access == wanted]
}

#' Selection of a card
#' @param spec JSON string (see the file header) or "" (no selection: all libraries)
#' @param metadata sample metadata
#' @param organism character(1)
#' @return rc_subset or NULL (no selection); error when the spec selects no library or filters on a
#' column that is not harmonised across studies
#' @keywords internal
showcase_subset <- function(spec, metadata, organism) {
  if (!is.character(spec) || !nzchar(trimws(spec))) return(NULL)
  s <- jsonlite::fromJSON(spec, simplifyVector = FALSE)
  metadata <- data.table::as.data.table(metadata)
  if ("ScientificName" %in% names(metadata)) metadata <- metadata[which(rc_home_host(ScientificName) == organism)]
  label <- s$label %||% "Showcase selection"
  val <- function(col) { v <- trimws(as.character(metadata[[col]])); v[is.na(v)] <- ""; v }
  if (identical(s$type, "studies")) {
    groups <- lapply(s$groups, function(entries) {
      unique(unlist(lapply(entries, function(e) {
        keep <- rep(TRUE, nrow(metadata))
        for (col in names(e)) {
          if (!col %in% names(metadata)) stop("Showcase selection: unknown column ", col)
          keep <- keep & val(col) %in% as.character(unlist(e[[col]]))
        }
        if (!any(keep)) stop("Showcase selection '", label, "': no library for ", paste(names(e), unlist(lapply(e, paste, collapse = "/")),
                                                                                    sep = " = ", collapse = ", "))
        as.character(metadata$Run[keep])
      })))
    })
    if (any(lengths(groups) == 0L)) stop("Showcase selection '", label, "': group without libraries (",
                                         paste(names(groups)[lengths(groups) == 0L], collapse = ", "), ")")
    x <- rc_subset(groups, organism, source = "metadata", label = label, recipe = list(showcase = "studies"))
  } else if (identical(s$type, "filter")) {
    filters <- lapply(s$filters, function(v) as.character(unlist(v)))
    bad <- setdiff(c(names(filters), s$split), showcase_safe_filter_columns())
    if (length(bad)) stop("Showcase selection: ", paste(bad, collapse = ", "), " is not harmonised across studies")
    for (col in names(filters)) data.table::set(metadata, j = col, value = val(col))
    x <- rc_subset_from_metadata(metadata, organism, filters = filters, split = s$split, label = label)
    if (isTRUE(s$paired)) x <- rc_subset_keep_paired(x, metadata)
    if (is.null(x)) stop("Showcase selection '", label, "': no study contains every group")
    if (!is.null(s$cap)) x <- rc_subset_cap_per_study(x, metadata, as.integer(s$cap))
    x$label <- label
  } else stop("Showcase selection: unknown type")
  x
}

#' View request of a card
#' @param card one row (list) of showcase_read()
#' @param metadata sample metadata
#' @return rc_view_request
#' @keywords internal
showcase_request <- function(card, metadata) {
  ne <- function(x) if (is.character(x) && length(x) == 1L && nzchar(x)) x else NULL
  subset <- showcase_subset(card$subset, metadata, card$organism)
  locus_set <- if (!is.null(ne(card$locus_set))) {
    parts <- regmatches(card$locus_set, regexpr(":", card$locus_set), invert = TRUE)[[1]]
    c(list(source = parts[1], id = parts[2]), if (!is.null(ne(card$anchor))) list(anchor = card$anchor))
  }
  level <- card$level
  rc_view_request(level, subset, locus = ne(card$locus), locus_set = locus_set,
                  target = if (identical(level, "single_locus")) ne(card$target) %||% "megabrowser",
                  translon = ne(card$translon),
                  organism = if (level %in% c("translons", "qc")) ne(card$organism))
}

#' Cards ready to draw: share link, number of libraries and studies of the selection
#'
#' A card whose selection cannot be built from the metadata (study not in this app) or does not fit
#' in a share link is dropped (never shown with a broken link); `attr(, "dropped")` names them.
#' @param cards showcase_read()
#' @param metadata sample metadata
#' @param collections character, collection names of the app (cards of other collections are dropped)
#' @return data.table: cards + url, n_libraries, n_studies, n_groups
#' @keywords internal
showcase_cards <- function(cards, metadata, collections = NULL) {
  dropped <- character()
  rows <- lapply(seq_len(nrow(cards)), function(i) {
    card <- as.list(cards[i])
    out <- tryCatch({
      if (!is.null(collections) && nzchar(card$collection) && !card$collection %in% collections) stop("collection not in this app")
      r <- showcase_request(card, metadata)
      q <- app_share_link_query(r, if (nzchar(card$collection)) card$collection)
      if ("subset_hash" %in% names(q)) stop("selection too large for a link")
      x <- r$subset
      n_st <- if (is.null(x)) NA_integer_ else {
        s <- as.character(metadata[[rc_study_column(metadata)]])[match(rc_subset_runs(x), as.character(metadata$Run))]
        length(unique(s[!is.na(s) & nzchar(s)]))
      }
      c(card, list(url = app_share_link_url(r, collection = if (nzchar(card$collection)) card$collection),
                   n_libraries = if (is.null(x)) NA_integer_ else length(rc_subset_runs(x)),
                   n_studies = n_st, n_groups = if (is.null(x)) NA_integer_ else length(x$groups)))
    }, error = function(e) { dropped <<- c(dropped, paste0(card$id, ": ", conditionMessage(e))); NULL })
    if (is.null(out)) NULL else data.table::as.data.table(out)
  })
  out <- data.table::rbindlist(rows, fill = TRUE)
  data.table::setattr(out, "dropped", dropped)
  out
}

#' Name of a level for the card foot
#' @keywords internal
showcase_level_label <- function(level, target = "") {
  if (level == "single_locus") return(c(megabrowser = "Heatmap", browser = "Tracks", ortholog = "Ortholog")[[if (nzchar(target)) target else "megabrowser"]])
  c(meta_loci = "Meta-loci", global = "Global", translons = "Translons", qc = "QC", data = "Data", gene_card = "Gene",
    codon_atlas = "Codon atlas")[[level]]
}

#' One showcase card (HTML)
#' @param card one row (list) of showcase_cards()
#' @keywords internal
showcase_card_ui <- function(card) {
  private <- identical(card$access, "private")
  sel <- if (is.na(card$n_libraries)) "all libraries" else rc_n_label(card$n_libraries, card$n_studies)
  cite <- if (nzchar(card$pmid)) shiny::tags$a(href = paste0("https://pubmed.ncbi.nlm.nih.gov/", strsplit(card$pmid, "[;, ]+")[[1]][1]),
                                               target = "_blank", rel = "noopener", card$citation) else card$citation
  shiny::tags$article(class = "rc-card rc-show-card", id = paste0("showcase-", card$id), `data-access` = card$access,
    shiny::tags$h3(card$title, if (private) shiny::tags$span(class = "rc-chip", style = "margin-left:6px;", shiny::icon("lock"), "Custom access")),
    shiny::tags$p(shiny::tags$span(class = "rc-show-k", "Claim"), card$claim),
    shiny::tags$p(shiny::tags$span(class = "rc-show-k", "Look for"), card$look_for),
    shiny::div(class = "rc-show-foot",
      shiny::tags$span(shiny::tags$em(card$organism), " · ", showcase_level_label(card$level, card$target), " · ", sel,
                       shiny::tags$br(), cite),
      shiny::tags$a(class = "btn btn-primary btn-sm rc-show-open", href = card$url, `data-card` = card$id,
                    shiny::icon("arrow-right"), "Open view")))
}

#' Showcase section (phase 4: part of the Tutorial page; Home stays fast)
#' @param id module id
#' @keywords internal
showcase_section_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tags$section(id = "rc-showcase", class = "rc-page rc-showcase",
    rc_pages_style(),
    shiny::tags$h2(class = "rc-page-title", "Showcase"),
    shiny::p(class = "rc-page-sub", "Published biology, reproduced in one click from public data. Each card opens a real view of the atlas ",
             "with its libraries selected; the claim is the cited paper's, the view lets you check it. The selection report of the opened view ",
             "shows which studies are compared."),
    shiny::tags$script(shiny::HTML(showcase_open_js(ns("open")))),
    # placeholder until the cards are built (replaced by the first render)
    htmltools::tagAppendChild(shiny::uiOutput(ns("cards")), rc_loading_note("Loading the showcase cards...")))
}

#' Client: a plain left click on "Open view" opens the card in this session (speed 2026-12-02)
#'
#' The link keeps its href (new tab, copy link, middle / modifier click and no-JS work as before). A plain
#' click is sent to the server instead (`input$open`), which applies the card's view request in the running
#' session: no page reload and no new Shiny session (ATF4 card, click to heatmap 3.7-4.9 s -> see
#' showcase_open_target()).
#' @param input_id namespaced input id
#' @return character(1) JavaScript
#' @keywords internal
showcase_open_js <- function(input_id) {
  sprintf("(function(){ if (window.rcShowcaseOpenBound) return; window.rcShowcaseOpenBound = true;
  document.addEventListener('click', function(e){
    var a = e.target && e.target.closest ? e.target.closest('a.rc-show-open[data-card]') : null;
    if (!a || e.defaultPrevented || e.button !== 0 || e.metaKey || e.ctrlKey || e.shiftKey || e.altKey) return;
    if (!window.Shiny || !Shiny.setInputValue || !Shiny.shinyapp || !Shiny.shinyapp.isConnected()) return;
    e.preventDefault();
    Shiny.setInputValue(%s, {id: a.getAttribute('data-card'), url: a.getAttribute('href')}, {priority: 'event'});
  }, true); })();", jsonlite::toJSON(input_id, auto_unbox = TRUE))
}

#' Where a clicked card opens
#'
#' In the running session when the card's view request can be read from its link and its collection is the
#' active one (or it names none); otherwise the link is opened as before (page load), e.g. a card of another
#' species, whose collection the page must load at start.
#' @param url character(1), the card's share link
#' @param active_collection character(1) or NULL, name of the active collection
#' @return list(mode = "session", request) or list(mode = "load", url)
#' @keywords internal
showcase_open_target <- function(url, active_collection = NULL) {
  parsed <- tryCatch(app_share_link_parse(url), error = function(e) NULL)
  same <- is.null(parsed$collection) || identical(parsed$collection, active_collection)
  if (!is.null(parsed$request) && same) return(list(mode = "session", request = parsed$request))
  list(mode = "load", url = url)
}

#' Showcase UI as its own tab (value "showcase"; the app shows the section inside the Tutorial instead)
#' @param id module id
#' @keywords internal
showcase_ui <- function(id) {
  shiny::tabPanel(title = "Showcase", value = "showcase", icon = shiny::icon("star"), showcase_section_ui(id))
}

#' Showcase server
#' @param id module id
#' @param metadata sample metadata (public)
#' @param collections character, collection names of the app
#' @param collection reactive, the active collection (ORFik experiment) or NULL
#' @return list(view_request = reactive(rc_view_request or NULL)): a clicked card opened in this session
#' @keywords internal
showcase_server <- function(id, metadata, collections = NULL, collection = shiny::reactive(NULL)) {
  shiny::moduleServer(id, function(input, output, session) {
    public <- showcase_cards(showcase_read(), metadata, collections)
    private <- shiny::reactive({
      # the private file is neither read nor rendered in a locked session
      if (!experimental_feature_enabled(session, "showcase_private")) return(NULL)
      path <- getOption("RiboCrypt.showcase_private")
      if (!is.character(path) || length(path) != 1L || !file.exists(path)) return(NULL)
      showcase_cards(showcase_read(path, access = "private"), metadata, collections)
    })
    output$cards <- shiny::renderUI({
      cards <- data.table::rbindlist(list(public, private()), fill = TRUE)
      if (!nrow(cards)) return(rc_empty_state("No showcase card fits the data of this app. The tutorial above has example links that work here.",
                                              icon = "star"))
      shiny::div(class = "rc-showcase-grid", lapply(seq_len(nrow(cards)), function(i) showcase_card_ui(as.list(cards[i]))))
    })
    # "Open view" clicked (showcase_open_js): open the card in this session when possible
    view_request <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$open, {
      cards <- data.table::rbindlist(list(public, private()), fill = TRUE)
      hit <- which(cards$id == input$open$id)
      shiny::req(length(hit) == 1L)
      url <- cards$url[hit]
      active <- tryCatch(name(collection()), error = function(e) NULL)
      target <- showcase_open_target(url, active)
      if (identical(target$mode, "session")) { view_request(NULL); view_request(target$request) }  # same card twice opens twice
      else shinyjs::runjs(sprintf("window.location.assign(%s);", jsonlite::toJSON(target$url, auto_unbox = TRUE)))
    })
    list(view_request = shiny::reactive(view_request()))
  })
}
