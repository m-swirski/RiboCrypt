# Atlas in numbers (phase 3, design_features/SPECS.md item 8; Data menu, tab value "census"):
# what is in the atlas: libraries and studies by species, year, tissue / cell line, inhibitor and
# QC grade. Counts only, always libraries AND studies (300 libraries from one study are labelled as
# such). The atlas-wide tables are computed once per app process from the sample metadata
# (census_tables(), cached); the species panel counts the libraries of the species' collection, so
# a clicked bar opens Select with exactly that many libraries. Local (private) experiments are
# excluded by construction: the page reads the public sample metadata and counts other modalities
# from non-local experiment names only.

#' Libraries and studies per label of one metadata column
#' @param metadata sample metadata (Run, BioProject / study_accession, the column)
#' @param by column name
#' @param top integer or NULL: keep the `top` largest labels
#' @return data.table(label, libraries, studies), largest first; empty labels are "(not stated)"
#' @keywords internal
census_counts <- function(metadata, by, top = NULL) {
  metadata <- data.table::as.data.table(metadata)
  empty <- data.table::data.table(label = character(), libraries = integer(), studies = integer())
  if (!nrow(metadata) || !by %in% names(metadata)) return(empty)
  study_col <- rc_study_column(metadata)
  v <- trimws(as.character(metadata[[by]])); v[is.na(v) | !nzchar(v)] <- "(not stated)"
  d <- data.table::data.table(label = v, run = as.character(metadata$Run),
                              study = if (is.null(study_col)) NA_character_ else as.character(metadata[[study_col]]))
  out <- d[, .(libraries = data.table::uniqueN(run), studies = data.table::uniqueN(study[!is.na(study) & nzchar(study)])), by = label]
  data.table::setorder(out, -libraries, label)
  if (!is.null(top)) out <- utils::head(out, top)
  out[]
}

#' Cross table of two metadata columns
#' @param metadata sample metadata
#' @param row,col column names
#' @param top_rows,top_cols labels kept (largest first); the other labels are pooled as "Other"
#' @return list(libraries, studies): integer matrices (rows x cols) with dimnames; the libraries
#' matrix sums to the number of libraries
#' @keywords internal
census_cross <- function(metadata, row, col, top_rows = 15L, top_cols = 6L) {
  metadata <- data.table::as.data.table(metadata)
  study_col <- rc_study_column(metadata)
  lab <- function(x, top) {
    v <- trimws(as.character(metadata[[x]])); v[is.na(v) | !nzchar(v)] <- "(not stated)"
    keep <- names(sort(table(v), decreasing = TRUE))[seq_len(min(top, length(unique(v))))]
    v[!v %in% keep] <- "Other"
    factor(v, levels = c(keep, if (any(v == "Other") && !"Other" %in% keep) "Other"))
  }
  d <- data.table::data.table(r = lab(row, top_rows), c = lab(col, top_cols),
                              study = if (is.null(study_col)) NA_character_ else as.character(metadata[[study_col]]))
  lib <- table(d$r, d$c)
  st <- d[, .(k = data.table::uniqueN(study[!is.na(study)])), by = .(r, c)]
  studies <- matrix(0L, nrow(lib), ncol(lib), dimnames = dimnames(lib))
  studies[cbind(as.integer(st$r), as.integer(st$c))] <- st$k
  list(libraries = matrix(as.integer(lib), nrow(lib), dimnames = list(rownames(lib), colnames(lib))), studies = studies)
}

#' Other modalities of the atlas from the experiment catalog (public study experiments only)
#' @param experiments data.table(name, samples) or NULL
#' @return data.table(modality, libraries, studies)
#' @keywords internal
census_modalities <- function(experiments) {
  empty <- data.table::data.table(modality = character(), libraries = integer(), studies = integer())
  if (is.null(experiments) || !all(c("name", "samples") %in% names(experiments))) return(empty)
  e <- experiments[!rc_is_local_experiment(name) & grepl("^(PRJ[A-Z]+|GSE|SRP|ERP|DRP)[0-9]+-", name)]
  suffix <- c(`RNA-seq` = "_RNA-seq$", Disome = "_disome$", `SSU (40S)` = "_SSU$", CAGE = "_CAGE$")
  out <- data.table::rbindlist(lapply(names(suffix), function(m) {
    hit <- e[grepl(suffix[[m]], name)]
    if (!nrow(hit)) return(NULL)
    data.table::data.table(modality = m, libraries = sum(as.integer(hit$samples), na.rm = TRUE), studies = nrow(hit))
  }))
  if (!nrow(out)) empty else out
}

#' Atlas-wide census tables (computed once per app process and metadata table)
#' @param metadata sample metadata (public)
#' @param experiments experiment catalog or NULL
#' @return list(total (libraries, studies, species), species (data.table species, clade, libraries, studies),
#' year (data.table year, clade, libraries, studies), modalities, inhibitor, graded_types)
#' @keywords internal
census_tables <- local({
  cache <- new.env(parent = emptyenv())
  function(metadata, experiments = NULL) {
    metadata <- data.table::as.data.table(metadata)
    key <- digest::digest(list(dim(metadata), names(metadata), utils::head(metadata$Run, 3), utils::tail(metadata$Run, 3),
                               if (!is.null(experiments)) nrow(experiments)), algo = "xxhash64")
    if (!is.null(cache[[key]])) return(cache[[key]])
    study_col <- rc_study_column(metadata)
    m <- data.table::data.table(
      run = as.character(metadata$Run),
      species = if ("ScientificName" %in% names(metadata)) rc_home_host(metadata$ScientificName) else NA_character_,
      study = if (is.null(study_col)) NA_character_ else as.character(metadata[[study_col]]),
      year = if ("YEAR" %in% names(metadata)) suppressWarnings(as.integer(metadata$YEAR)) else NA_integer_)
    taxonomy <- utils::read.csv(system.file("home", "species_clades.csv", package = "RiboCrypt"), stringsAsFactors = FALSE)
    m[, clade := taxonomy$clade[match(species, taxonomy$species)]]
    m[is.na(clade), clade := "Other"]
    n_st <- function(s) data.table::uniqueN(s[!is.na(s) & nzchar(s)])
    species <- m[!is.na(species), .(libraries = data.table::uniqueN(run), studies = n_st(study)), by = .(species, clade)]
    data.table::setorder(species, -libraries, species)
    year <- m[!is.na(year), .(libraries = data.table::uniqueN(run), studies = n_st(study)), by = .(year, clade)]
    data.table::setorder(year, year, clade)
    value <- list(total = list(libraries = data.table::uniqueN(m$run), studies = n_st(m$study),
                               species = data.table::uniqueN(m$species[!is.na(m$species)])),
                  species = species, year = year, modalities = census_modalities(experiments),
                  inhibitor = census_counts(metadata, "INHIBITOR"),
                  libtype = census_counts(metadata, "LIBRARYTYPE"))
    assign(key, value, envir = cache)
    value
  }
})

#' Metadata rows of one species, restricted to the Runs of its collection when given
#' @param metadata sample metadata
#' @param species character(1) (home page species name)
#' @param runs character or NULL (Runs of the collection)
#' @keywords internal
census_species_rows <- function(metadata, species, runs = NULL) {
  metadata <- data.table::as.data.table(metadata)
  rows <- metadata[which(rc_home_host(ScientificName) == species)]
  if (!is.null(runs)) rows <- rows[Run %in% runs]
  rows
}

#' Subset for a clicked census label
#' @param rows census_species_rows()
#' @param organism character(1)
#' @param filters named list(column = label); "(not stated)" selects empty labels
#' @return rc_subset or NULL (no library)
#' @keywords internal
census_subset <- function(rows, organism, filters) {
  f <- lapply(filters, function(v) if (identical(v, "(not stated)")) c("", " ") else v)
  for (col in names(f)) data.table::set(rows, j = col, value = {
    v <- trimws(as.character(rows[[col]])); v[is.na(v)] <- ""; v })
  label <- paste(sprintf("%s = %s", names(filters), unlist(filters)), collapse = ", ")
  x <- tryCatch(rc_subset_from_metadata(rows, organism, filters = f, label = label), error = function(e) NULL)
  if (!is.null(x)) x$recipe$filters <- filters
  x
}

# ---- plots ---------------------------------------------------------------------------------------

#' Shared plotly look of the census (transparent background, recessive grid, no mode bar)
#' @keywords internal
census_layout <- function(p, ..., margin = list(l = 8, r = 8, t = 8, b = 8)) {
  p <- plotly::layout(p, paper_bgcolor = "rgba(0,0,0,0)", plot_bgcolor = "rgba(0,0,0,0)",
                      font = list(color = "#253f47", size = 12.5), margin = margin,
                      hoverlabel = list(bgcolor = "#ffffff", bordercolor = "#e2ebe8", font = list(color = "#253f47", size = 12.5)), ...)
  plotly::config(p, displayModeBar = FALSE, responsive = TRUE)
}

census_axis <- function(...) list(gridcolor = "#edf2f1", zeroline = FALSE, linecolor = "#dfe7e5", fixedrange = TRUE, ...)

#' Ranked horizontal bars: libraries per label, studies in the bar label and the hover
#' @param tab census_counts()
#' @param source plotly source id (click events)
#' @param colour bar colour
#' @keywords internal
census_bar_plot <- function(tab, source, colour = "#218477", compact = FALSE) {
  tab <- tab[rev(seq_len(nrow(tab)))]
  lab <- factor(tab$label, levels = tab$label)
  p <- plotly::plot_ly(tab, x = ~libraries, y = lab, type = "bar", orientation = "h", source = source,
                       height = max(150, 24 * nrow(tab) + 60), customdata = ~label, marker = list(color = colour),
                       text = ~sprintf("%s · %s", format(libraries, big.mark = ",", trim = TRUE),
                                       ifelse(studies == 1L, "1 study", paste(format(studies, big.mark = ",", trim = TRUE), "studies"))),
                       textposition = "outside", cliponaxis = FALSE, textfont = list(color = "#74888a", size = 11.5),
                       hovertemplate = "<b>%{customdata}</b><br>%{text}<br><i>click: open in Select</i><extra></extra>")
  p <- census_layout(p, xaxis = census_axis(title = list(text = "Libraries", font = list(size = 12)), rangemode = "tozero",
                                            range = c(0, max(tab$libraries, 1) * if (compact) 2.2 else 1.45), nticks = if (compact) 4 else 8),
                     yaxis = list(title = "", fixedrange = TRUE, ticksuffix = " ", automargin = TRUE),
                     margin = list(l = 8, r = 8, t = 4, b = 36), bargap = 0.38)
  plotly::event_register(p, "plotly_click")
}

#' Libraries per publication year, stacked by clade (Home tree colours)
#' @param year census_tables()$year
#' @keywords internal
census_growth_plot <- function(year) {
  cols <- rc_clade_colours()
  clades <- intersect(names(cols), unique(year$clade))
  clades <- c(clades, setdiff(unique(year$clade), clades))
  p <- plotly::plot_ly(height = 340)
  for (cl in unique(clades)) {
    d <- year[clade == cl]
    p <- plotly::add_trace(p, type = "bar", x = d$year, y = d$libraries, name = cl, customdata = d$studies,
                           marker = list(color = if (cl %in% names(cols)) cols[[cl]] else "#B0B0B0", line = list(color = "#ffffff", width = 1)),
                           hovertemplate = paste0("<b>", cl, " %{x}</b><br>%{y:,} libraries · %{customdata} studies<extra></extra>"))
  }
  census_layout(p, barmode = "stack", bargap = 0.28,
                xaxis = census_axis(title = list(text = "Publication year", font = list(size = 12)), dtick = 2, showgrid = FALSE),
                yaxis = census_axis(title = list(text = "Libraries", font = list(size = 12)), tickformat = ","),
                legend = list(orientation = "h", y = 1.02, yanchor = "bottom", x = 0, font = list(size = 11.5), traceorder = "normal"),
                margin = list(l = 8, r = 8, t = 8, b = 40))
}

#' Species treemap: area = libraries, colour = clade
#' @param species census_tables()$species
#' @param source plotly source id
#' @keywords internal
census_species_plot <- function(species, source) {
  cols <- rc_clade_colours()
  col_of <- function(cl) ifelse(cl %in% names(cols), cols[cl], "#B0B0B0")
  clade <- species[, .(libraries = sum(libraries), studies = sum(studies)), by = clade]
  labels <- c(clade$clade, species$species)
  parents <- c(rep("", nrow(clade)), paste0("clade:", species$clade))
  values <- c(clade$libraries, species$libraries)
  studies <- c(clade$studies, species$studies)
  p <- plotly::plot_ly(type = "treemap", source = source, height = 340, labels = labels, parents = parents, values = values,
                       ids = c(paste0("clade:", clade$clade), species$species), branchvalues = "total",
                       customdata = c(rep("", nrow(clade)), species$species), textinfo = "label+value", tiling = list(pad = 2),
                       text = format(studies, big.mark = ",", trim = TRUE),
                       marker = list(colors = unname(c(col_of(clade$clade), col_of(species$clade))), line = list(color = "#ffffff", width = 1.5)),
                       textfont = list(color = "#ffffff", size = 12.5), pathbar = list(visible = FALSE),
                       hovertemplate = "<b>%{label}</b><br>%{value:,} libraries \u00b7 %{text} studies<extra></extra>")
  p <- census_layout(p, margin = list(l = 0, r = 0, t = 0, b = 0))
  plotly::event_register(p, "plotly_click")
}

#' QC grade share per year (100 % stacked columns)
#' @param tab data.table(year, grade, n)
#' @keywords internal
census_grade_plot <- function(tab) {
  cols <- qc_grade_colours()
  tab <- data.table::copy(tab)[, share := n / sum(n), by = year]
  p <- plotly::plot_ly(height = 300)
  for (g in intersect(names(cols), unique(as.character(tab$grade)))) {
    d <- tab[as.character(grade) == g]
    p <- plotly::add_trace(p, type = "bar", x = d$year, y = d$share, name = g, customdata = d$n,
                           marker = list(color = cols[[g]], line = list(color = "#ffffff", width = 1)),
                           hovertemplate = paste0("<b>Grade ", g, ", %{x}</b><br>%{y:.0%} · %{customdata} libraries<extra></extra>"))
  }
  census_layout(p, barmode = "stack", bargap = 0.28,
                xaxis = census_axis(title = list(text = "Publication year", font = list(size = 12)), dtick = 2, showgrid = FALSE),
                yaxis = census_axis(title = list(text = "Share of libraries", font = list(size = 12)), tickformat = ".0%", range = c(0, 1)),
                legend = list(orientation = "h", y = 1.02, yanchor = "bottom", x = 0, font = list(size = 11.5), traceorder = "normal"),
                margin = list(l = 8, r = 8, t = 8, b = 40))
}

#' Cross table heatmap: colour = libraries (log scale), cell text = libraries (studies)
#' @param cross census_cross()
#' @param source plotly source id
#' @keywords internal
census_cross_plot <- function(cross, source, xlab = "Inhibitor", compact = FALSE) {
  lib <- cross$libraries[rev(seq_len(nrow(cross$libraries))), , drop = FALSE]
  st <- cross$studies[rownames(lib), , drop = FALSE]
  z <- log10(lib); z[lib == 0L] <- NA
  txt <- matrix(ifelse(lib == 0L, "", if (compact) format(lib, big.mark = ",", trim = TRUE) else
    sprintf("%s (%s)", format(lib, big.mark = ",", trim = TRUE), st)), nrow(lib))
  ticks <- c(1, 10, 100, 1000, 10000); ticks <- ticks[ticks <= max(lib, 1) * 1.5]
  p <- plotly::plot_ly(type = "heatmap", source = source, height = max(220, 26 * nrow(lib) + 80), x = colnames(lib), y = rownames(lib), z = z, text = txt,
                       texttemplate = "%{text}", textfont = list(size = 11), xgap = 2, ygap = 2,
                       customdata = matrix(sprintf("%s libraries · %s studies", format(lib, big.mark = ",", trim = TRUE), st), nrow(lib)),
                       colorscale = list(list(0, "#e3eefc"), list(0.5, "#5598e7"), list(1, "#104281")), zmin = 0, zmax = max(log10(max(lib, 10)), 1),
                       colorbar = list(title = list(text = "Libraries", font = list(size = 11.5)), tickvals = log10(ticks),
                                       ticktext = format(ticks, big.mark = ",", trim = TRUE), thickness = 10, len = 0.6, outlinewidth = 0),
                       hovertemplate = "<b>%{y} × %{x}</b><br>%{customdata}<br><i>click: open in Select</i><extra></extra>", hoverongaps = FALSE, showscale = !compact)
  p <- census_layout(p, xaxis = list(title = list(text = xlab, font = list(size = 12)), side = "top", fixedrange = TRUE, type = "category", showgrid = FALSE),
                     yaxis = list(title = "", fixedrange = TRUE, type = "category", automargin = TRUE, ticksuffix = " ", showgrid = FALSE),
                     margin = list(l = 8, r = 8, t = 48, b = 8))
  plotly::event_register(p, "plotly_click")
}

# ---- module --------------------------------------------------------------------------------------

#' Atlas in numbers UI (Data menu)
#' @param id module id
#' @keywords internal
census_ui <- function(id) {
  ns <- shiny::NS(id)
  card <- function(class, title, ..., export = NULL, note = NULL) shiny::div(class = paste("rc-card", class),
    shiny::div(class = "rc-card-head", shiny::div(class = "rc-card-title", title), export), ...,
    if (!is.null(note)) shiny::p(class = "rc-card-note", note))
  spin <- function(x) shinycssloaders::withSpinner(x, color = "#218477", type = 7, size = 0.5, proxy.height = "160px")
  shiny::tabPanel(title = "Atlas in numbers", value = "census", icon = shiny::icon("chart-column"),
    rc_pages_style(),
    shiny::div(class = "rc-page rc-census",
      shiny::tags$h2(class = "rc-page-title", "Atlas in numbers"),
      shiny::p(class = "rc-page-sub", "What is in the atlas. Every count is given as libraries and studies: the study is the unit of ",
               "replication. Click a species, bar or cell to open those libraries in Select."),
      shiny::uiOutput(ns("tiles")),
      shiny::div(class = "rc-grid",
        card("rc-col-6", "Growth: Ribo-seq libraries per publication year", spin(plotly::plotlyOutput(ns("growth"), height = "340px")),
             export = rc_export_ui(ns("export_growth")), note = "Stacked by clade (colours as on the Home tree). Year = publication year of the study."),
        card("rc-col-6", "Species (area = libraries)", spin(plotly::plotlyOutput(ns("species_map"), height = "340px")),
             export = rc_export_ui(ns("export_species")), note = "Click a clade to zoom, a species to open it in Select.")),
      shiny::div(class = "rc-card", style = "margin-top:16px;",
        shiny::div(class = "rc-card-head",
          shiny::div(class = "rc-inline-select",
            shiny::tags$label(`for` = ns("species"), class = "rc-card-title", style = "margin:0;", "Species"),
            shiny::selectInput(ns("species"), NULL, choices = NULL, selectize = FALSE, width = "auto"),
            shiny::tags$label(`for` = ns("by"), class = "rc-card-title", style = "margin:0 0 0 10px;", "Label"),
            shiny::selectInput(ns("by"), NULL, choices = c(Tissue = "TISSUE", `Cell line` = "CELL_LINE", Fraction = "FRACTION"),
                               selectize = FALSE, width = "auto")),
          shiny::uiOutput(ns("species_note"), inline = TRUE))),
      shiny::div(class = "rc-grid",
        card("rc-col-7", shiny::textOutput(ns("label_title"), inline = TRUE), spin(plotly::plotlyOutput(ns("labels"), height = "auto")),
             export = rc_export_ui(ns("export_labels")), note = shiny::textOutput(ns("label_note"), inline = TRUE)),
        shiny::div(class = "rc-col-5", style = "display:flex;flex-direction:column;gap:16px;min-width:0;",
          card("", "Translation inhibitor", spin(plotly::plotlyOutput(ns("inhibitor"), height = "auto")),
               note = "Harmonised across studies; \"(not stated)\" = no inhibitor label in the sample sheet."),
          card("", "QC grade share by publication year", shiny::uiOutput(ns("grade_box")))),
        card("rc-col-12", shiny::textOutput(ns("cross_title"), inline = TRUE), spin(plotly::plotlyOutput(ns("cross"), height = "auto")),
             export = rc_export_ui(ns("export_cross")),
             note = "Cell text: libraries (studies; on phones libraries only, studies on tap). Colour: libraries, log scale. A cell with many libraries from one study is one experiment, not broad evidence."))))
}

#' Atlas in numbers server
#' @param id module id
#' @param metadata sample metadata (public)
#' @param experiments experiment catalog (other modalities) or NULL
#' @param collections character, collection names of the app
#' @param collection reactive ORFik experiment of the active collection or NULL (default species)
#' @return list(select_request)
#' @keywords internal
census_server <- function(id, metadata, experiments = NULL, collections = character(), collection = shiny::reactive(NULL)) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    select_request <- shiny::reactiveVal(NULL)
    tabs <- census_tables(metadata, experiments)
    fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
    phone <- rc_session_is_cellphone(session)

    output$tiles <- shiny::renderUI({
      tile <- function(value, label, title = NULL) shiny::div(class = "rc-tile", title = title,
        shiny::div(class = "rc-tile-value", value), shiny::div(class = "rc-tile-label", label))
      mod <- tabs$modalities
      shiny::div(class = "rc-tiles",
        tile(fmt(tabs$total$libraries), "Ribo-seq libraries", "Libraries in the curated sample sheet"),
        tile(fmt(tabs$total$studies), "studies (BioProjects)"),
        tile(fmt(tabs$total$species), "species"),
        lapply(seq_len(nrow(mod)), function(i) tile(fmt(mod$libraries[i]), paste(mod$modality[i], "libraries"),
          sprintf("%s study experiments in the app (counted from the experiment catalog)", fmt(mod$studies[i])))))
    })
    output$growth <- plotly::renderPlotly(census_growth_plot(tabs$year))
    output$species_map <- plotly::renderPlotly(census_species_plot(tabs$species, ns("species_map")))

    # species panel
    shiny::observe({
      sp <- tabs$species
      active <- tryCatch(as.character(BiocGenerics::organism(collection())), error = function(e) NULL)
      current <- shiny::isolate(input$species)
      selected <- if (!is.null(current) && nzchar(current) && current %in% sp$species) current else
        if (!is.null(active) && active %in% sp$species) active else sp$species[1]
      shiny::updateSelectInput(session, "species", selected = selected,
                               choices = stats::setNames(sp$species, sprintf("%s (%s)", sp$species, fmt(sp$libraries))))
    })
    sp_collection <- shiny::reactive(rc_organism_collection(shiny::req(input$species), collections))
    sp_experiment <- shiny::reactive({
      col <- sp_collection()
      if (is.null(col)) return(NULL)
      tryCatch(rc_read_experiment(col, validate = FALSE, output.env = new.env()), error = function(e) NULL)
    })
    sp_rows <- shiny::reactive({
      shiny::req(input$species %in% tabs$species$species)
      df <- sp_experiment()
      runs <- if (is.null(df)) NULL else tryCatch(qc_collection_runs(df)$Run, error = function(e) NULL)
      census_species_rows(metadata, input$species, runs)
    })
    by <- shiny::reactive(if (isTRUE(input$by %in% c("TISSUE", "CELL_LINE", "FRACTION"))) input$by else "TISSUE")
    by_label <- shiny::reactive(c(TISSUE = "Tissue", CELL_LINE = "Cell line", FRACTION = "Fraction")[[by()]])
    top_n <- if (phone) 15L else 20L
    label_all <- shiny::reactive(census_counts(sp_rows(), by()))
    label_tab <- shiny::reactive(utils::head(label_all(), top_n))
    inhibitor_tab <- shiny::reactive(utils::head(census_counts(sp_rows(), "INHIBITOR"), 10L))
    cross <- shiny::reactive(census_cross(sp_rows(), by(), "INHIBITOR", top_rows = if (phone) 10L else 15L, top_cols = if (phone) 4L else 6L))

    output$species_note <- shiny::renderUI({
      rows <- sp_rows(); col <- sp_collection()
      k <- data.table::uniqueN(rows[[rc_study_column(rows)]])
      shiny::tags$span(class = "rc-card-note", style = "margin:0;",
        if (is.null(col)) paste0(rc_n_label(nrow(rows), k), " in the sample sheet; no collection in the app (bars cannot be opened in Select).")
        else paste0(rc_n_label(nrow(rows), k), " in collection ", col, "."))
    })
    output$label_title <- shiny::renderText(sprintf("%s (top %d)", by_label(), min(top_n, nrow(label_all()))))
    output$label_note <- shiny::renderText({
      a <- label_all()
      sprintf("%d %s labels in total%s. Bar label: libraries · studies.", nrow(a), tolower(by_label()),
              if (nrow(a) > top_n) sprintf("; the %d shown hold %.0f %% of the libraries", top_n, 100 * sum(label_tab()$libraries) / sum(a$libraries)) else "")
    })
    output$cross_title <- shiny::renderText(sprintf("%s × inhibitor", by_label()))
    output$labels <- plotly::renderPlotly({
      shiny::validate(shiny::need(nrow(label_tab()) > 0L, "No libraries for this species."))
      census_bar_plot(label_tab(), ns("labels"), compact = phone)
    })
    output$inhibitor <- plotly::renderPlotly({
      shiny::validate(shiny::need(nrow(inhibitor_tab()) > 0L, "No libraries for this species."))
      census_bar_plot(inhibitor_tab(), ns("inhibitor"), colour = "#2a78d6", compact = phone)
    })
    output$cross <- plotly::renderPlotly({
      shiny::validate(shiny::need(nrow(sp_rows()) > 0L, "No libraries for this species."))
      census_cross_plot(cross(), ns("cross"), compact = phone)
    })
    grades <- shiny::reactive({
      df <- sp_experiment()
      if (is.null(df)) return(NULL)
      tab <- tryCatch(qc_collection_data(df)$table, error = function(e) NULL)
      if (is.null(tab) || !"grade" %in% names(tab)) return(NULL)
      rows <- sp_rows()
      d <- data.table::data.table(year = suppressWarnings(as.integer(rows$YEAR)),
                                  grade = as.character(tab$grade)[match(rows$Run, tab$Run)])
      d[is.na(grade), grade := "not graded"]
      d <- d[!is.na(year), .(n = .N), by = .(year, grade)]
      if (!nrow(d) || all(d$grade == "not graded")) return(NULL)
      d
    })
    output$grade_box <- shiny::renderUI({
      if (is.null(grades())) return(shiny::p(class = "rc-card-note",
        "No QC grades for this species (grades need the collection's frame table; Ribo-seq only)."))
      shiny::tagList(plotly::plotlyOutput(ns("grades"), height = "300px"),
        shiny::p(class = "rc-card-note", "Ribo-seq libraries of the collection. Grade rules: QC page. Hover for the number of libraries per year."))
    })
    output$grades <- plotly::renderPlotly(census_grade_plot(shiny::req(grades())))

    # clicks -> Select
    send <- function(filters) {
      col <- sp_collection()
      if (is.null(col)) return(shiny::showNotification("This species has no collection in the app.", type = "warning"))
      x <- census_subset(data.table::copy(sp_rows()), as.character(BiocGenerics::organism(shiny::req(sp_experiment()))), filters)
      if (is.null(x)) return(shiny::showNotification("No library with this label.", type = "warning"))
      select_request(rc_select_request(x, col))
    }
    click <- function(source) suppressWarnings(plotly::event_data("plotly_click", source = ns(source), priority = "event"))
    shiny::observeEvent(click("labels"), {
      lab <- click("labels")$customdata[[1]]
      if (length(lab)) send(stats::setNames(list(as.character(lab)), by()))
    })
    shiny::observeEvent(click("inhibitor"), {
      lab <- click("inhibitor")$customdata[[1]]
      if (length(lab)) send(list(INHIBITOR = as.character(lab)))
    })
    shiny::observeEvent(click("cross"), {
      e <- click("cross")
      if (!length(e$x) || !length(e$y) || "Other" %in% c(e$x, e$y)) return(shiny::showNotification(
        "\"Other\" pools several labels: choose a named cell.", type = "message", duration = 3))
      send(stats::setNames(list(as.character(e$y), as.character(e$x)), c(by(), "INHIBITOR")))
    })
    shiny::observeEvent(click("species_map"), {
      e <- click("species_map")
      sp <- as.character(e$customdata[[1]] %||% "")
      if (length(sp) != 1L || !sp %in% tabs$species$species) return()  # a clade: plotly zooms
      col <- rc_organism_collection(sp, collections)
      if (is.null(col)) return(shiny::showNotification(paste(sp, "has no collection in the app."), type = "message", duration = 3))
      select_request(rc_select_request(NULL, col))
    })

    # exports
    prov <- function(sentence, species = FALSE, n = NULL, k = NULL) shiny::reactive({
      if (species) {
        rows <- sp_rows()
        rc_export_provenance(page = "Atlas in numbers", sentence = sentence(), collection = sp_collection(), organism = input$species,
                             n_libraries = nrow(rows), n_studies = data.table::uniqueN(rows[[rc_study_column(rows)]]))
      } else rc_export_provenance(page = "Atlas in numbers", sentence = sentence(), organism = sprintf("%d species", tabs$total$species),
                                  n_libraries = tabs$total$libraries, n_studies = tabs$total$studies)
    })
    rc_export_server("export_growth", plot_id = ns("growth"), data = shiny::reactive(tabs$year),
                     provenance = prov(function() "Ribo-seq libraries and studies per publication year and clade (counts)."),
                     filename = shiny::reactive("ribocrypt_atlas_growth"))
    rc_export_server("export_species", plot_id = ns("species_map"), data = shiny::reactive(tabs$species),
                     provenance = prov(function() "Ribo-seq libraries and studies per species (counts)."),
                     filename = shiny::reactive("ribocrypt_atlas_species"))
    rc_export_server("export_labels", plot_id = ns("labels"), data = label_all,
                     provenance = prov(function() sprintf("Libraries and studies per %s label (counts; curated sample sheet).", tolower(by_label())), species = TRUE),
                     filename = shiny::reactive(paste0("ribocrypt_atlas_", gsub(" ", "_", input$species), "_", tolower(by()))))
    rc_export_server("export_cross", plot_id = ns("cross"),
                     data = shiny::reactive({
                       cr <- cross()
                       d <- data.table::as.data.table(as.table(cr$libraries))
                       data.table::setnames(d, c(by(), "INHIBITOR", "libraries"))
                       d[, studies := as.vector(cr$studies)]
                       d
                     }),
                     provenance = prov(function() sprintf("Libraries and studies per %s label and inhibitor (counts).", tolower(by_label())), species = TRUE),
                     filename = shiny::reactive(paste0("ribocrypt_atlas_", gsub(" ", "_", input$species), "_", tolower(by()), "_x_inhibitor")))
    list(select_request = shiny::reactive(select_request()))
  })
}
