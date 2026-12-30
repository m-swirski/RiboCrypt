# Species pairing: every collection (all_samples-<Organism>) has a paired merged track
# (all_merged-<Organism>, the main master, never an inhibitor / modality split). The app keeps ONE
# species state (v2$species); the Home wheel, Select, Tracks and Translons write it, and every page
# follows it through the side of the pair it reads (rc_species_pairing_pages()).
# Developer docs: docs/development/species-pairing.md

#' Is species pairing on?
#'
#' On by default. Turned off by the app parameter `browser_options["species_pairing"] = "FALSE"`
#' (wins) or by `options(RiboCrypt.species_pairing = FALSE)`.
#' @param browser_options named character vector of RiboCrypt_app() or NULL
#' @return logical(1)
#' @keywords internal
rc_species_pairing_enabled <- function(browser_options = NULL) {
  v <- if (!is.null(browser_options) && "species_pairing" %in% names(browser_options))
    browser_options[["species_pairing"]] else getOption("RiboCrypt.species_pairing", TRUE)
  v <- suppressWarnings(as.logical(v))
  !(length(v) == 1L && isFALSE(v))
}

#' Pages and the side of the species pair they read
#'
#' @return data.frame(page, tab, source, note); source is "collection", "merged", "both" or "writer"
#' @keywords internal
rc_species_pairing_pages <- function() {
  p <- function(page, tab, source, note) data.frame(page = page, tab = tab, source = source, note = note)
  rbind(
    p("Home species wheel", "home", "writer", "sets the species and opens Tracks on the merged track (the collection follows for Select)"),
    p("Select (UMAP / table)", "Observatory", "collection", "writer too: its species dropdown sets the species"),
    p("Heatmap (MegaBrowser)", "MegaBrowser", "collection", "switches when opened"),
    p("Meta-loci", "metalocus", "collection", ""),
    p("Global / Differential", "global", "collection", ""),
    p("Codon atlas", "codon_atlas", "collection", ""),
    p("Stop codons", "stop_atlas", "collection", ""),
    p("Start codons", "tis_atlas", "collection", ""),
    p("Ortholog", "ortholog", "collection", ""),
    p("Gene card", "gene_card", "collection", ""),
    p("QC", "qc", "collection", ""),
    p("Single locus > Tracks", "browser", "merged", "writer too: choosing an experiment of another species sets it; default gene ATF4 ortholog"),
    p("Translons", "Predicted Translons", "merged", "translon table of the merged track; writer on Load / atlas click"),
    p("Navbar search", "app_search", "merged", "gene index of the merged track, else of the collection"),
    p("Context bar", "context_bar", "both", "library count from the collection, gene symbols from the merged gene list"),
    p("Share links", "share", "both", "levels carry collection=, Tracks carries dff=<merged>")
  )
}

#' Species of a collection / merged track name ("all_merged-Mus_musculus" -> "Mus musculus")
#' @param name character
#' @return character (NA when the name is not all_samples- / all_merged-)
#' @keywords internal
rc_species_of_name <- function(name) {
  name <- as.character(name)
  ok <- grepl("^all_(samples|merged)-", name)
  out <- rep(NA_character_, length(name))
  out[ok] <- gsub("_", " ", sub("^all_(samples|merged)-", "", name[ok]))
  out
}

#' Species pairing of one organism
#'
#' @param organism character(1), e.g. "Homo sapiens"
#' @param experiments character names or a data.frame with a `name` column (and optionally `libtypes`)
#'   of every experiment the app has (merged tracks and collections)
#' @param enabled logical(1), pairing on (rc_species_pairing_enabled())
#' @return list of class rc_species_pairing: organism, collection ("all_samples-<Org>" or NA),
#'   merged ("all_merged-<Org>" or NA; exact name, so inhibitor / modality splits never pair),
#'   translons (merged track with a translon table or NA), status ("paired", "collection_only",
#'   "merged_only", "none"), message (fallback text or ""), enabled, pages (rc_species_pairing_pages())
#' @export
#' @examples
#' p <- rc_species_pairing("Homo sapiens", c("all_samples-Homo_sapiens", "all_merged-Homo_sapiens"))
#' p$merged
rc_species_pairing <- function(organism, experiments, enabled = rc_species_pairing_enabled()) {
  stopifnot(is.character(organism), length(organism) == 1L, !is.na(organism))
  names <- as.character(if (is.data.frame(experiments)) experiments$name else experiments)
  key <- gsub(" ", "_", trimws(organism), fixed = TRUE)
  find <- function(prefix) {
    hit <- names[tolower(names) == tolower(paste0(prefix, key))]
    if (length(hit)) hit[1] else NA_character_
  }
  collection <- find("all_samples-")
  merged <- find("all_merged-")
  translons <- merged
  if (!is.na(merged) && is.data.frame(experiments) && "libtypes" %in% colnames(experiments)) {
    lt <- experiments$libtypes[match(merged, experiments$name)]
    if (!isTRUE(lt == "RFP") || grepl("Escherichia_coli", merged)) translons <- NA_character_
  }
  status <- if (!is.na(collection) && !is.na(merged)) "paired" else if (!is.na(collection))
    "collection_only" else if (!is.na(merged)) "merged_only" else "none"
  message <- switch(status,
    paired = "",
    collection_only = sprintf("%s has a collection but no merged track: Tracks and Translons keep their current species.", organism),
    merged_only = sprintf("%s has a merged track but no collection: Select and the collection pages keep their current species.", organism),
    none = sprintf("%s has neither a collection nor a merged track in this app.", organism))
  structure(list(organism = organism, collection = collection, merged = merged, translons = translons,
                 status = status, message = message, enabled = isTRUE(enabled),
                 pages = rc_species_pairing_pages()), class = "rc_species_pairing")
}

#' @export
print.rc_species_pairing <- function(x, ...) {
  cat("Species pairing:", x$organism, sprintf("(%s%s)\n", x$status, if (x$enabled) "" else ", pairing off"))
  cat("  collection:", x$collection, "\n  merged:    ", x$merged, "\n")
  if (nzchar(x$message)) cat(" ", x$message, "\n")
  invisible(x)
}

#' Species pairings of every organism of the app (built once at app start)
#'
#' @param experiments character names or a data.frame with `name` (and `libtypes`)
#' @param enabled logical(1)
#' @return data.table(organism, collection, merged, translons, status), attribute "enabled"
#' @keywords internal
rc_species_pairings <- function(experiments, enabled = rc_species_pairing_enabled()) {
  names <- as.character(if (is.data.frame(experiments)) experiments$name else experiments)
  orgs <- sort(unique(stats::na.omit(rc_species_of_name(names))))
  # inhibitor / modality splits (all_merged-Homo_sapiens_CHX -> "Homo sapiens CHX") are not organisms
  orgs <- orgs[!vapply(orgs, function(o) any(startsWith(o, paste0(setdiff(orgs, o), " "))), logical(1))]
  rows <- lapply(orgs, function(o) {
    p <- rc_species_pairing(o, experiments, enabled)
    data.table(organism = o, collection = p$collection, merged = p$merged,
               translons = p$translons, status = p$status)
  })
  out <- if (length(rows)) rbindlist(rows) else
    data.table(organism = character(), collection = character(), merged = character(),
               translons = character(), status = character())
  attr(out, "enabled") <- isTRUE(enabled)
  out
}

#' Look up one organism in rc_species_pairings()
#' @return rc_species_pairing or NULL
#' @keywords internal
rc_species_pairing_lookup <- function(pairings, organism) {
  if (!is.character(organism) || length(organism) != 1L || is.na(organism) || !nzchar(organism)) return(NULL)
  i <- match(tolower(organism), tolower(pairings$organism))
  if (is.na(i)) return(NULL)
  structure(list(organism = pairings$organism[i], collection = pairings$collection[i],
                 merged = pairings$merged[i], translons = pairings$translons[i],
                 status = pairings$status[i],
                 message = rc_species_pairing(pairings$organism[i], c(pairings$collection[i], pairings$merged[i]))$message,
                 enabled = isTRUE(attr(pairings, "enabled")), pages = rc_species_pairing_pages()),
            class = "rc_species_pairing")
}

#' Default gene of a species' Tracks view: the ATF4 ortholog (GCN4 in yeast), if in the gene list
#' @param gene_name_list data.table, column 2 = gene label ("SYMBOL-geneid")
#' @param symbols preferred symbols, case-insensitive, in order
#' @return character(1) label or character()
#' @keywords internal
rc_species_default_gene <- function(gene_name_list, symbols = c("ATF4", "ATF4A", "GCN4", "ATF4B")) {
  if (is.null(gene_name_list) || !length(gene_name_list) || !nrow(gene_name_list)) return(character())
  labels <- unique(as.character(gene_name_list[[2]]))
  sym <- toupper(sub("-.*$", "", labels))
  for (s in symbols) { i <- match(s, sym); if (!is.na(i)) return(labels[i]) }
  character()
}

#' Organism of an ORFik experiment (NA when unknown)
#' @keywords internal
rc_exp_organism <- function(df) {
  if (is.null(df)) return(NA_character_)
  if (is.character(df)) return(rc_species_of_name(df[1]))
  o <- tryCatch(as.character(BiocGenerics::organism(df))[1], error = function(e) NA_character_)
  if (length(o) != 1L || is.na(o) || !nzchar(o)) {
    o <- tryCatch(rc_species_of_name(name(df)), error = function(e) NA_character_)
  }
  if (length(o) != 1L) NA_character_ else o
}

#' Shared species state: wire the writers and followers of v2$species
#'
#' Writers: Home wheel (rc_species_set()), Select's collection (v2$collection), Tracks' experiment
#' (df), Translons (inside predicted_translons_server). Followers: Select (collection request without
#' tab switch), Tracks (rv$exp <- merged), Translons (its select). Loops are cut by equality guards and
#' by "pending" targets: while a follower is switching to the requested species (<= 30 s) a late
#' event of the old species from that follower is ignored.
#' @param session shiny session
#' @param v2 rc_app_v2_state()
#' @param rv Tracks' shared reactive values (genome, exp)
#' @param df reactive ORFik experiment of Tracks
#' @param pairings rc_species_pairings()
#' @param default_collection name of the collection Select opens by default (no request needed)
#' @param defer_seconds hold a collection request made while Tracks is shown until Tracks drew (at most this many
#'   seconds); 0 requests at once
#' @return invisible v2$species
#' @keywords internal
rc_species_sync_server <- function(session, v2, rv, df, pairings, default_collection = NULL,
                                   defer_seconds = getOption("ribocrypt.species_collection_defer", 6)) {
  species <- v2$species
  pend <- v2$species_pending
  # Speed (t1210-rc-speed-r3): a species switch made on Tracks moves the hidden Select page (and the pages that
  # follow the collection: gene card, QC, context bar) AFTER Tracks has drawn, so the draw does not wait for ~1-8 s
  # of collection work in the same R process. The held request runs right after the flush of the next Tracks draw
  # ("Update plot" / auto-draw), when the user leaves Tracks, or after `defer_seconds`, whichever comes first.
  # options(ribocrypt.species_collection_defer = 0) requests at once (the old order).
  root_input <- tryCatch(session$rootScope()$input, error = function(e) session$input)
  tracks_shown <- function() isTRUE(defer_seconds > 0) && identical(shiny::isolate(root_input$navbarID), "browser")
  held <- shiny::reactiveVal(NULL)
  collection_org <- function() {
    col <- shiny::isolate(v2$collection())
    if (is.null(col)) rc_species_of_name(default_collection %||% NA_character_) else rc_exp_organism(col)
  }
  release <- function(token = NULL) {
    # timer / onFlushed callbacks can fire after the session ended: never touch its reactives then
    if (isTRUE(tryCatch(session$isClosed(), error = function(e) TRUE))) return(invisible(FALSE))
    h <- tryCatch(shiny::isolate(held()), error = function(e) NULL)
    if (is.null(h) || (!is.null(token) && !identical(token, h$token))) return(invisible(FALSE))
    held(NULL)
    if (identical(shiny::isolate(species()), h$org) && !identical(collection_org(), h$org)) {
      pend$collection <- list(org = h$org, time = Sys.time())
      rc_request_collection(v2, h$collection, session, switch_tab = FALSE)
    }
    invisible(TRUE)
  }
  shiny::observeEvent(root_input[["browser-go"]], {
    if (!is.null(held())) session$onFlushed(function() try(shiny::withReactiveDomain(session, release()), silent = TRUE), once = TRUE)
  }, ignoreInit = TRUE)
  shiny::observeEvent(root_input$navbarID, if (!tracks_shown()) release(), ignoreInit = TRUE)
  recent <- function(p, org) !is.null(p) && identical(p$org, org) && difftime(Sys.time(), p$time, units = "secs") < 30
  blocked <- function(p, org) !is.null(p) && !identical(p$org, org) && difftime(Sys.time(), p$time, units = "secs") < 30
  species(rc_exp_organism(shiny::isolate(df())))
  shiny::observeEvent(df(), {
    o <- rc_exp_organism(df())
    if (blocked(pend$tracks, o)) return()
    pend$tracks <- NULL
    rc_species_set(v2, o)
  }, ignoreInit = TRUE)
  # The default collection arrives late (Select is prepared in the background): it is no choice of a species. Without
  # this check it moved Tracks from a link's species without a collection (nothing pending) back to the default one.
  select_org <- collection_org()
  shiny::observeEvent(v2$collection(), {
    o <- rc_exp_organism(v2$collection())
    same_species <- identical(o, select_org)
    select_org <<- o
    if (blocked(pend$collection, o)) return()
    pend$collection <- NULL
    if (same_species) return()
    rc_species_set(v2, o)
  }, ignoreInit = TRUE)
  shiny::observeEvent(species(), {
    org <- species()
    p <- rc_species_pairing_lookup(pairings, org)
    if (is.null(p)) return()
    notes <- character()
    col <- shiny::isolate(v2$collection())
    col_org <- if (is.null(col)) rc_species_of_name(default_collection %||% NA_character_) else rc_exp_organism(col)
    if (!identical(col_org, p$organism) && !recent(pend$collection, p$organism)) {
      if (!is.na(p$collection)) {
        pend$collection <- list(org = p$organism, time = Sys.time())
        if (tracks_shown()) {
          token <- paste(p$organism, as.numeric(Sys.time()))
          held(list(org = p$organism, collection = p$collection, token = token))
          later::later(function() try(shiny::withReactiveDomain(session, release(token)), silent = TRUE), defer_seconds)
        } else {
          held(NULL)
          rc_request_collection(v2, p$collection, session, switch_tab = FALSE)
        }
      } else notes <- c(notes, p$message)
    }
    if (!identical(rc_exp_organism(shiny::isolate(df())), p$organism) && !recent(pend$tracks, p$organism)) {
      if (!is.na(p$merged)) {
        pend$tracks <- list(org = p$organism, time = Sys.time())
        rv$genome <- "ALL"
        rv$exp <- p$merged
      } else notes <- c(notes, p$message)
    }
    if (length(notes)) shiny::showNotification(unique(notes)[1], type = "message", duration = 6, session = session)
  }, ignoreInit = FALSE, ignoreNULL = TRUE)
  invisible(species)
}

#' Set the shared species (no-op when unchanged)
#' @param v2 rc_app_v2_state()
#' @param organism character(1)
#' @param pending_collection logical: the caller already requested the collection
#' @return TRUE if the species changed
#' @keywords internal
rc_species_set <- function(v2, organism, pending_collection = FALSE) {
  if (is.null(v2$species) || !is.character(organism) || length(organism) != 1L ||
      is.na(organism) || !nzchar(organism)) return(invisible(FALSE))
  if (pending_collection) v2$species_pending$collection <- list(org = organism, time = Sys.time())
  if (identical(shiny::isolate(v2$species()), organism)) return(invisible(FALSE))
  v2$species(organism)
  invisible(TRUE)
}

#' Gene index of the navbar search for the active species
#'
#' Tracks' gene list when Tracks shows the species (or pairing is off), else the gene list of the
#' active collection (a species with a collection but no merged track).
#' @keywords internal
rc_species_search_index <- function(v2, df, gene_name_list) {
  shiny::reactive({
    sp <- if (!is.null(v2$species)) v2$species() else NULL
    if (is.null(sp) || identical(rc_exp_organism(df()), sp)) return(gene_name_list())
    col <- v2$collection()
    if (is.null(col) || !identical(rc_exp_organism(col), sp)) return(gene_name_list())
    tryCatch(get_gene_name_categories(col), error = function(e) gene_name_list())
  })
}
