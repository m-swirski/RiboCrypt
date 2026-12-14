# Home page: interactive RiboCrypt atlas tree (paper Fig. 1A). The tree topology, clade colours and
# silhouettes with their leader lines are static (inst/home/atlas_tree.json, layout precomputed by
# inst/scripts/build_home_atlas_tree.R); library
# and study counts come from the session's experiment catalog and metadata, so access control filters them.
# Click a species -> input$home_select_species -> rc_home_server() returns the resolved target (collection
# and merged track); the app server sets the species and opens Single locus > Tracks on the merged track
# (rc_home_click_target(); Håkon 2026-12-08: not Select).

# Display names on the home page: host of "host x pathogen" genomes; organism names of custom references that
# are not species names (reference folder names kept as they are). Fallback only: names, clades and the hover
# details come from species_info.csv of the reference folder where it exists (rc_species_info(), species_info.R).
rc_home_display_names <- c("Sars rozman2016" = "Murine coronavirus")

#' Home page species name of an organism
#' @param x character, organism names of the experiment catalog
#' @return character, host species of "host x pathogen" genomes, display names of custom references
#' @keywords internal
rc_home_host <- function(x) {
  x <- sub(" x .*$", "", as.character(x))
  i <- x %in% names(rc_home_display_names)
  x[i] <- unname(rc_home_display_names[x[i]])
  x
}

#' Group of an experiment name (for the "open an experiment directly" list)
#' @param x character, experiment names
#' @return character group per name
#' @keywords internal
rc_home_groups <- function(x) {
  out <- rep("Single experiments", length(x))
  out[grepl("^all_merged-", x)] <- "Merged tracks"
  out[grepl("^all_merged-.*_modalities$", x)] <- "Modalities"
  out[grepl("^all_samples-", x)] <- "Collections"
  out[grepl("^all_(cell_lines|tissues|inhibitors|translation_phase|sample_origin|cancer_status)", x)] <- "Collections"
  out
}

#' Where a click on a species goes
#'
#' The collection `all_samples-<Genus_species>` opens the Select level; species without a collection fall
#' back to their merged track `all_merged-<Genus_species>`, else to their first experiment (merged tracks,
#' collections, then single studies).
#' @param species character(1), home page species name
#' @param all_exp data.table of experiments (columns name, organism)
#' @param collections character, experiment names usable as Select collections (default all_exp$name)
#' @return list(species, collection = name or NULL, experiment = fallback name or NULL)
#' @keywords internal
rc_home_select_target <- function(species, all_exp, collections = all_exp$name) {
  stopifnot(is.character(species), length(species) == 1L)
  key <- gsub(" ", "_", species, fixed = TRUE)
  collection <- paste0("all_samples-", key)
  collection <- if (collection %in% collections) collection else NULL
  e <- all_exp$name[!is.na(all_exp$organism) & rc_home_host(all_exp$organism) == species]
  merged <- paste0("all_merged-", key)
  experiment <- if (merged %in% all_exp$name) merged else if (length(e)) {
    g <- match(rc_home_groups(e), c("Merged tracks", "Collections", "Modalities", "Single experiments"))
    e[order(g, e)][1]
  } else NULL
  list(species = species, collection = collection, experiment = experiment)
}

#' Page a species click opens (pure)
#'
#' Single locus > Tracks (tab "browser") on the species' merged track `all_merged-<Genus_species>`; the
#' collection is still set, so Select, the context bar and the collection pages show the species when
#' visited. Species without a collection open their fallback experiment in Tracks (as before); a species
#' with a collection but no merged track opens Select (Tracks has nothing paired to draw).
#' @param t list from rc_home_select_target()
#' @return list(tab = "browser" or "Observatory", collection = name or NULL, experiment = name or NULL
#'  (the experiment Tracks shows; NULL when the tab is Select))
#' @keywords internal
rc_home_click_target <- function(t) {
  merged <- paste0("all_merged-", gsub(" ", "_", t$species, fixed = TRUE))
  tracks <- !is.null(t$experiment) && (is.null(t$collection) || identical(tolower(t$experiment), tolower(merged)))
  list(tab = if (tracks) "browser" else "Observatory", collection = t$collection, experiment = if (tracks) t$experiment)
}

#' Species catalog of the home page
#'
#' One row per species of the experiment catalog: clade, libraries and studies in the session metadata
#' (studies = distinct BioProject, else study_accession) and the click target. Species with a
#' species_info.csv get its display name, binomial, common name, taxid, lineage, strain, assembly,
#' annotation and genetic codes (shown on hover); the clade is its `group`, else inst/home/species_clades.csv.
#' @param all_exp data.table of experiments (columns name, organism)
#' @param metadata data.table of sample metadata (ScientificName, Run, BioProject / study_accession) or NULL
#' @param collections character, experiment names usable as Select collections
#' @param species_info rc_species_info() table or NULL (no species info: old names and clades)
#' @return data.frame name, clade, libraries, studies, collection, experiment, then the species info
#'  columns display, binomial, common_name, taxid, kingdom, lineage, strain, assembly, annotation,
#'  genetic_code, mito_genetic_code (NA without species info)
#' @keywords internal
rc_home_catalog <- function(all_exp, metadata, collections = all_exp$name, species_info = rc_species_info(all_exp)) {
  sp <- unique(rc_home_host(all_exp$organism)); sp <- sort(sp[!is.na(sp) & nzchar(sp)])
  taxonomy <- utils::read.csv(system.file("home", "species_clades.csv", package = "RiboCrypt"), stringsAsFactors = FALSE)
  out <- data.frame(name = sp, clade = taxonomy$clade[match(sp, taxonomy$species)], libraries = 0L, studies = 0L,
                    stringsAsFactors = FALSE)
  info <- rc_home_species_info(sp, all_exp, species_info)
  has_group <- !is.na(info$group) & nzchar(info$group)
  out$clade[has_group] <- info$group[has_group]
  out$clade[is.na(out$clade)] <- "Unclassified"
  stats <- rc_home_counts(metadata)
  i <- match(out$name, stats$species); ok <- !is.na(i)
  out$libraries[ok] <- stats$libraries[i[ok]]; out$studies[ok] <- stats$studies[i[ok]]
  targets <- lapply(out$name, rc_home_select_target, all_exp = all_exp, collections = collections)
  out$collection <- vapply(targets, function(t) t$collection %||% NA_character_, character(1))
  out$experiment <- vapply(targets, function(t) t$experiment %||% NA_character_, character(1))
  cbind(out, info[, setdiff(names(info), "group"), drop = FALSE])
}

#' Species info of home page species (the row of the species' own, non-composite reference)
#' @param species character, home page species names (rc_home_host())
#' @param all_exp data.table of experiments (columns name, organism)
#' @param species_info rc_species_info() table or NULL
#' @return data.frame, one row per species: display, binomial, common_name, taxid, kingdom, lineage,
#'  strain, assembly, annotation, genetic_code, mito_genetic_code, group (NA where unknown)
#' @keywords internal
rc_home_species_info <- function(species, all_exp, species_info = NULL) {
  cols <- c("display", "binomial", "common_name", "taxid", "kingdom", "lineage", "strain", "assembly",
            "annotation", "genetic_code", "mito_genetic_code", "group")
  out <- as.data.frame(stats::setNames(rep(list(rep(NA_character_, length(species))), length(cols)), cols),
                       stringsAsFactors = FALSE)
  if (is.null(species_info) || !nrow(species_info) || !length(species)) return(out)
  si <- data.table::as.data.table(species_info)[info_found %in% TRUE & !(kingdom %in% c("Composite", "Construct"))]
  if (!nrow(si)) return(out)
  si <- si[order(rc_home_host(organism) != organism)]  # the species' own reference before a renamed folder
  i <- match(species, rc_home_host(si$organism))
  ok <- !is.na(i); r <- si[i[ok]]
  paste_na <- function(...) {
    x <- vapply(seq_len(nrow(r)), function(k) {
      v <- unlist(lapply(list(...), `[`, k)); v <- v[!is.na(v) & nzchar(v)]
      if (length(v)) paste(unique(v), collapse = " ") else NA_character_
    }, character(1))
    x
  }
  lineage <- vapply(seq_len(nrow(r)), function(k) {
    v <- c(r$phylum[k], r$class[k], r$order[k], r$family[k]); v <- v[!is.na(v) & nzchar(v)]
    if (length(v)) paste(v, collapse = " \u203a ") else NA_character_
  }, character(1))
  out$display[ok] <- r$display_name
  out$binomial[ok] <- r$scientific_name
  out$common_name[ok] <- r$common_name
  out$taxid[ok] <- r$species_taxid
  out$kingdom[ok] <- r$kingdom
  out$lineage[ok] <- lineage
  out$strain[ok] <- r$strain
  out$assembly[ok] <- paste_na(r$assembly_name, r$assembly_accession)
  out$annotation[ok] <- paste_na(r$annotation_source, r$annotation_release)
  out$genetic_code[ok] <- r$genetic_code
  out$mito_genetic_code[ok] <- ifelse(r$mito_genetic_code %in% c("0", ""), NA_character_, r$mito_genetic_code)
  out$group[ok] <- r$group
  out
}

#' Libraries and studies per home page species
#' @param metadata data.table or NULL
#' @param total logical, TRUE: one row with distinct totals over all (kept) species
#' @param species character or NULL, keep only these species
#' @return data.table species, libraries, studies (total = TRUE: libraries, studies)
#' @keywords internal
rc_home_counts <- function(metadata, total = FALSE, species = NULL) {
  empty <- data.table::data.table(species = character(), libraries = integer(), studies = integer())
  if (is.null(metadata) || !nrow(metadata) || !"ScientificName" %in% names(metadata)) return(empty)
  study_col <- intersect(c("BioProject", "study_accession"), names(metadata))[1]
  m <- data.table::data.table(species = rc_home_host(metadata$ScientificName),
    run = if ("Run" %in% names(metadata)) metadata$Run else seq_len(nrow(metadata)),
    study = if (is.na(study_col)) NA_character_ else metadata[[study_col]])
  if (!is.null(species)) { k <- m$species %in% species; m <- m[k] }   # outside [ ]: species is also a column
  by <- if (total) NULL else "species"
  m[, .(libraries = data.table::uniqueN(run, na.rm = TRUE), studies = data.table::uniqueN(study, na.rm = TRUE)), by = by]
}

#' Home asset URL with a content hash, so browsers reload home.css / home.js after an update
#' @param file file name inside inst/home
#' @keywords internal
rc_home_asset <- function(file) {
  path <- system.file("home", file, package = "RiboCrypt")
  v <- if (nzchar(path)) substr(unname(tools::md5sum(path)), 1, 8) else as.character(utils::packageVersion("RiboCrypt"))
  paste0("rc-home/", file, "?v=", v)
}

#' Species choices of the "Find a species" box: value = home page species, label = display name
#' (with the binomial when they differ, e.g. "SARS-CoV-2 (Betacoronavirus pandemicum)")
#' @param species character, home page species
#' @inheritParams rc_home_catalog
#' @return named character (names are labels)
#' @keywords internal
rc_home_species_choices <- function(species, all_exp, species_info = rc_species_info(all_exp)) {
  info <- rc_home_species_info(species, all_exp, species_info)
  label <- ifelse(is.na(info$display), species, info$display)
  extra <- ifelse(!is.na(info$binomial) & info$binomial != label, info$binomial,
                  ifelse(!is.na(info$common_name) & nzchar(info$common_name), info$common_name, NA_character_))
  label <- ifelse(is.na(extra), label, paste0(label, " (", extra, ")"))
  stats::setNames(species, label)
}

#' Home page UI
#' @param home_html path to a trusted HTML fragment shown as the page heading
#' @param all_exp data.table of experiments
#' @param metadata data.table or NULL (unused; kept for the UI call signature)
#' @keywords internal
rc_home_ui <- function(home_html, all_exp, metadata = NULL) {
  species <- sort(unique(rc_home_host(all_exp$organism)))
  species <- rc_home_species_choices(species, all_exp)
  shiny::tabPanel("Home", value = "home", icon = shiny::icon("house"),
    shiny::tags$head(shiny::tags$link(rel = "stylesheet", href = rc_home_asset("home.css")),
                     shiny::tags$script(src = rc_home_asset("home.js"))),
    shiny::div(class = "rc-home", shiny::includeHTML(home_html),
      # the app search (same module as the context bar's box, hidden on Home): the entry point for a gene / translon / Run / study
      shiny::div(class = "rc-home-search",
        app_search_ui("app_search", placeholder = "Search a gene, translon, study or Run: ATF4, pep1, SRR14421803",
                      instance = "home", class = "rc-home-search-box")),
      # phones: the species finder comes before the long species list (it was below ~15 screens of list)
      shiny::tags$style(shiny::HTML("@media (max-width: 767px) { .rc-home-layout { display: flex; flex-direction: column; }
        .rc-home-layout > .rc-home-side { order: -1; } }")),
      shiny::fluidRow(class = "rc-home-layout",
        shiny::column(9, shiny::div(class = "rc-home-card",
          shiny::div(id = "rc-home-root", `data-base` = "rc-home/",
            shiny::tags$svg(id = "rc-home-atlas", role = "group", xmlns = "http://www.w3.org/2000/svg",
              `aria-label` = "Atlas tree of species with Ribo-seq. Use Tab or the arrow keys to move between species, Enter to select."),
            shiny::div(id = "rc-home-list", class = "rc-home-list", role = "list", `aria-label` = "Species by clade"),
            shiny::div(id = "rc-home-tooltip", class = "rc-home-tooltip", role = "tooltip"),
            shiny::div(id = "rc-home-legend", class = "rc-home-legend"),
            shiny::div(id = "rc-home-extra", class = "rc-home-extra"),
            shiny::tags$details(id = "rc-home-credits", class = "rc-home-credits",
              shiny::tags$summary("About the tree and image credits"),
              shiny::p()),
            shiny::helpText("Tree: species tree of the RiboCrypt paper (Fig. 1A; Open Tree of Life, no branch lengths).",
              "Bar: Ribo-seq libraries on a log scale. Libraries = sequencing runs; studies = BioProjects.",
              # QA 2026-12-14 #18: the totals' scope, and where the other scope is reconciled
              "Totals: species with an experiment in this app (browsable).",
              "Data > Atlas in numbers counts the whole curated sample sheet and lists the difference.")))),
        shiny::column(3, class = "rc-home-side", shiny::div(class = "rc-home-card",
          shiny::h3("Find a species"),
          # named controls (QA round 2, item 16): a visually hidden label bound to the selectize input (for = *-selectized)
          shiny::selectizeInput("home_species", shiny::tags$span(class = "visually-hidden", "Find a species"), choices = c("", species), selected = "", width = "100%",
            options = list(placeholder = "Type a species name")),
          shiny::helpText("Opens its merged track in Single locus > Tracks / Heatmap."),
          shiny::tags$hr(),
          shiny::h3("Open an experiment directly"),
          shiny::selectizeInput("home_experiment", shiny::tags$span(class = "visually-hidden", "Open an experiment directly"), choices = NULL, width = "100%",
            options = list(placeholder = "Study, merged track or collection", maxOptions = 200)),
          shiny::actionButton("home_open", "Open in Tracks", class = "btn-primary btn-sm")))),
      shiny::div(class = "rc-home-foot", experimental_unlock_ui(shiny::NS(NULL), variant = "home"))))
}

#' Home page server
#'
#' Sends the species catalog to the atlas tree and resolves clicks (input$home_select_species, from the
#' tree, the phone list or the chips) and the species search into a target.
#' @param input,output,session shiny
#' @param all_exp data.table of experiments
#' @param metadata data.table of sample metadata (already filtered by access control) or NULL
#' @param rv browser reactiveValues (genome, exp) for "open an experiment directly"
#' @param collections character, experiment names usable as Select collections (e.g. all_exp_meta$name)
#' @return reactive: NULL or list(species, collection, experiment, n); n counts selections so a repeated
#'  click on the same species still fires. rc_home_click_target() turns it into the page to open.
#' @keywords internal
rc_home_server <- function(input, output, session, all_exp, metadata, rv, collections = all_exp$name) {
  home_data <- rc_home_data_cached(all_exp, metadata, collections)  # app-level: 0.5 s per session otherwise
  catalog <- home_data$catalog; totals <- home_data$totals
  msg <- rc_home_message(home_data, phone = rc_session_is_cellphone(session))
  session$sendCustomMessage("rc-home-atlas", msg)

  selected <- shiny::reactiveVal(NULL)
  pick <- function(species) {
    if (!(length(species) == 1L && is.character(species) && species %in% catalog$name)) return(invisible(NULL))
    t <- rc_home_select_target(species, all_exp, collections)
    if (is.null(t$collection) && is.null(t$experiment)) return(invisible(NULL))
    t$n <- (shiny::isolate(selected())$n %||% 0L) + 1L
    selected(t)
  }
  # the client value is only a hint: the target is resolved again from the species name
  shiny::observeEvent(input$home_select_species, pick(input$home_select_species$species))
  shiny::observeEvent(input$home_species, if (nzchar(input$home_species)) pick(input$home_species))

  ord <- order(match(rc_home_groups(all_exp$name), c("Merged tracks", "Collections", "Modalities", "Single experiments")),
               all_exp$name)
  shiny::updateSelectizeInput(session, "home_experiment", server = TRUE, selected = character(),
    choices = stats::setNames(all_exp$name[ord], paste(rc_home_host(all_exp$organism[ord]), all_exp$name[ord], sep = " · ")))
  shiny::observeEvent(input$home_open, {
    exp <- input$home_experiment
    if (!(length(exp) == 1L && exp %in% all_exp$name)) {  # QA2-18: say what is missing instead of doing nothing
      return(shiny::showNotification("Choose an experiment under 'Open an experiment directly' first (type a study, merged track or collection).",
                                     type = "warning", duration = 5))
    }
    rv$genome <- "ALL"; rv$exp <- exp
    shiny::updateNavbarPage(session, "navbarID", selected = "browser")
  })
  selected
}
