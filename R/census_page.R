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

#' Caption of the label chart: stated labels and unlabelled libraries counted apart (QA 2026-12-13, 05:
#' "(not stated)" is missing annotation, not a label)
#' @param counts census_counts() of all labels
#' @param what character(1), lower-case label kind ("tissue")
#' @param top_n integer, labels drawn
#' @return character(1)
#' @keywords internal
census_label_note <- function(counts, what, top_n = 20L) {
  missing <- counts$label == "(not stated)"
  n <- sum(!missing)
  unstated <- sum(counts$libraries[missing])
  shown <- utils::head(counts, top_n)
  paste0(sprintf("%d stated %s label%s", n, what, if (n == 1L) "" else "s"),
         if (unstated > 0L) sprintf("; %s without a %s label (\"(not stated)\" bar)", rc_n_label(unstated, sum(counts$studies[missing])), what) else "",
         if (nrow(counts) > top_n) sprintf("; the %d bars shown hold %.0f %% of the libraries", top_n,
                                           100 * sum(shown$libraries) / sum(counts$libraries)) else "",
         ". Bar label: libraries \u00b7 studies.")
}

#' Run list of an Atlas species chart: one row per library with the label(s) it is counted under
#' @param rows metadata rows of the species (census_species_data()$rows)
#' @param cols character, metadata columns of the chart (e.g. "TISSUE", or c("TISSUE", "INHIBITOR"))
#' @return data.table(Run, study, <cols>; empty labels "(not stated)")
#' @keywords internal
census_run_list <- function(rows, cols) {
  rows <- data.table::as.data.table(rows)
  study_col <- rc_study_column(rows)
  out <- data.table::data.table(Run = as.character(rows$Run),
                                study = if (is.null(study_col)) NA_character_ else as.character(rows[[study_col]]))
  for (cl in cols) {
    v <- if (cl %in% names(rows)) trimws(as.character(rows[[cl]])) else rep(NA_character_, nrow(rows))
    v[is.na(v) | !nzchar(v)] <- "(not stated)"
    data.table::set(out, j = cl, value = v)
  }
  unique(out, by = "Run")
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

#' Cache key of a metadata table (+ experiment catalog) for the census caches
#' @inheritParams census_tables
#' @return character(1)
#' @keywords internal
census_key <- function(metadata, experiments = NULL) {
  digest::digest(list(dim(metadata), names(metadata), utils::head(metadata$Run, 3), utils::tail(metadata$Run, 3),
                      if (!is.null(experiments)) nrow(experiments)), algo = "xxhash64")
}

#' Process-wide memo of the census (shared by all sessions; one app = a few metadata keys)
#' @param key character(1)
#' @param expr value, evaluated only on a miss
#' @keywords internal
census_memo <- local({
  cache <- new.env(parent = emptyenv())
  function(key, expr) {
    if (is.null(key)) return(cache)  # census_memo(NULL): the environment (tests reset it)
    if (!exists(key, envir = cache, inherits = FALSE)) assign(key, expr, envir = cache)
    get(key, envir = cache, inherits = FALSE)
  }
})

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
    key <- census_key(metadata, experiments)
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

#' Pre-made country of the depositing laboratory per study (shipped with the package)
#'
#' One row per BioProject (bioproject, study_accessions, iso3, country), made from the Supplementary
#' Note 1 world map (ribocrypt_paper scripts/SN1r_07_worldmap.py + SN1r_07b_worldmap_app_table.py).
#' @param file path of the csv
#' @return data.table
#' @keywords internal
census_country_table <- local({
  cache <- NULL
  function(file = system.file("home", "census_study_country.csv", package = "RiboCrypt")) {
    if (!nzchar(file) || !file.exists(file)) return(NULL)
    if (is.null(cache) || !identical(attr(cache, "file"), file)) {
      tab <- data.table::fread(file, colClasses = "character", na.strings = NULL)
      data.table::setattr(tab, "file", file)
      cache <<- tab
    }
    cache
  }
})

#' Libraries and studies per country of the depositing laboratory
#'
#' Joins the per-study country table to the loaded sample metadata, so the counts follow the metadata
#' (new studies without a country and studies with country "unknown" are counted as not resolved).
#' @param metadata sample metadata (Run, BioProject and/or study_accession)
#' @param countries census_country_table()
#' @return list(countries = data.table(iso3, country, libraries, studies) largest first,
#' unresolved = list(libraries, studies), total = list(libraries, studies))
#' @keywords internal
census_country_counts <- function(metadata, countries = census_country_table()) {
  metadata <- data.table::as.data.table(metadata)
  run <- as.character(metadata$Run)
  study <- rep(NA_character_, nrow(metadata)); iso3 <- study; name <- study
  if (!is.null(countries) && nrow(countries)) {
    alias <- strsplit(countries$study_accessions, ";", fixed = TRUE)
    keys <- data.table::data.table(acc = c(countries$bioproject, unlist(alias)),
                                   i = c(seq_len(nrow(countries)), rep(seq_len(nrow(countries)), lengths(alias))))
    keys <- keys[nzchar(acc) & !duplicated(acc)]
    for (col in intersect(c("BioProject", "study_accession"), names(metadata))) {
      todo <- is.na(study)
      hit <- keys$i[match(as.character(metadata[[col]])[todo], keys$acc)]
      study[todo] <- countries$bioproject[hit]
    }
    i <- match(study, countries$bioproject)
    iso3 <- countries$iso3[i]; name <- countries$country[i]
  }
  sc <- rc_study_column(metadata)
  raw_study <- if (is.null(sc)) rep(NA_character_, nrow(metadata)) else as.character(metadata[[sc]])
  d <- data.table::data.table(run = run, study = ifelse(is.na(study), raw_study, study), iso3 = iso3, country = name)
  bad <- is.na(d$iso3) | !nzchar(d$iso3) | d$iso3 == "unknown"
  n_st <- function(s) data.table::uniqueN(s[!is.na(s) & nzchar(s)])
  out <- d[!bad, .(libraries = data.table::uniqueN(run), studies = n_st(study)), by = .(iso3, country)]
  data.table::setorder(out, -libraries, country)
  list(countries = out[],
       unresolved = list(libraries = data.table::uniqueN(d$run[bad]), studies = n_st(d$study[bad])),
       total = list(libraries = data.table::uniqueN(d$run), studies = n_st(d$study)))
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

#' World map: libraries per country of the depositing laboratory (colour = log10 libraries)
#' @param tab census_country_counts()$countries
#' @param compact phone layout (smaller, horizontal colour bar)
#' @keywords internal
census_country_map <- function(tab, compact = FALSE) {
  ticks <- c(1, 10, 100, 1000, 10000); ticks <- ticks[ticks <= max(tab$libraries, 10) * 1.5]
  fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
  p <- plotly::plot_ly(type = "choropleth", locations = tab$iso3, locationmode = "ISO-3", z = log10(tab$libraries),
                       zmin = 0, zmax = log10(max(tab$libraries, 10)), height = if (compact) 260 else 380,
                       text = tab$country, customdata = sprintf("%s libraries · %s", fmt(tab$libraries),
                         ifelse(tab$studies == 1L, "1 study", paste(fmt(tab$studies), "studies"))),
                       colorscale = list(list(0, "#d9efe9"), list(0.5, "#4fae98"), list(1, "#0c4f45")),
                       marker = list(line = list(color = "#ffffff", width = 0.5)),
                       colorbar = list(title = list(text = "Libraries", font = list(size = 11.5)), tickvals = log10(ticks),
                                       ticktext = fmt(ticks), thickness = 10, outlinewidth = 0,
                                       orientation = if (compact) "h" else "v", len = if (compact) 0.7 else 0.6,
                                       x = if (compact) 0.5 else 1, xanchor = if (compact) "center" else "left",
                                       y = if (compact) -0.02 else 0.5, yanchor = if (compact) "top" else "middle"),
                       hovertemplate = "<b>%{text}</b><br>%{customdata}<extra></extra>")
  census_layout(p, geo = list(projection = list(type = "natural earth"), showframe = FALSE, showcoastlines = FALSE,
                              showcountries = TRUE, countrycolor = "#ffffff", showland = TRUE, landcolor = "#eef2f1",
                              bgcolor = "rgba(0,0,0,0)", lataxis = list(range = c(-58, 85)), fitbounds = FALSE),
                dragmode = FALSE, margin = list(l = 0, r = 0, t = 0, b = if (compact) 40 else 0))
}

#' Top countries as horizontal bars (libraries; studies in the label)
#' @param tab census_country_counts()$countries
#' @param top number of countries
#' @keywords internal
census_country_bar <- function(tab, top = 12L, compact = FALSE) {
  tab <- utils::head(tab, top)
  tab <- tab[rev(seq_len(nrow(tab)))]
  fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
  p <- plotly::plot_ly(x = tab$libraries, y = factor(tab$country, levels = tab$country), type = "bar", orientation = "h",
                       height = max(150, 24 * nrow(tab) + 60), marker = list(color = "#218477"),
                       text = sprintf("%s · %s", fmt(tab$libraries), ifelse(tab$studies == 1L, "1 study", paste(fmt(tab$studies), "studies"))),
                       textposition = "outside", cliponaxis = FALSE, textfont = list(color = "#74888a", size = 11.5),
                       hovertemplate = "<b>%{y}</b><br>%{text}<extra></extra>")
  census_layout(p, xaxis = census_axis(title = list(text = "Libraries", font = list(size = 12)), rangemode = "tozero",
                                       range = c(0, max(tab$libraries, 1) * if (compact) 2.2 else 1.6), nticks = 4),
                yaxis = list(title = "", fixedrange = TRUE, ticksuffix = " ", automargin = TRUE),
                margin = list(l = 8, r = 8, t = 4, b = 36), bargap = 0.38)
}

#' QC grade share per year (100 \% stacked columns)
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

# ---- pre-rendered page (process-wide; speed) --------------------------------------------------

#' Default (not species-specific) census plots, built once per process, metadata key and device
#'
#' The plotly objects are built (plotly_build) once; renderPlotly then only serialises them, and the
#' outputs are also bindCache'd in the app cache, so a new session gets the page without recomputation.
#' @inheritParams census_tables
#' @param phone logical(1) phone layout
#' @param ns_prefix module namespace prefix ("census-"), part of the plotly event sources
#' @return list(tabs, country (census_country_counts()), growth, species_map, country_map, country_bar; plots
#'  NULL when there is nothing to draw)
#' @keywords internal
census_default_plots <- function(metadata, experiments = NULL, phone = FALSE, ns_prefix = "census-") {
  key <- census_key(metadata, experiments)
  census_memo(paste("default", key, isTRUE(phone), ns_prefix), {
    tabs <- census_tables(metadata, experiments)
    country <- census_memo(paste("country", key), census_country_counts(metadata))
    has_country <- nrow(country$countries) > 0L
    list(tabs = tabs, country = country,
         growth = plotly::plotly_build(census_growth_plot(tabs$year)),
         species_map = plotly::plotly_build(census_species_plot(tabs$species, paste0(ns_prefix, "species_map"))),
         country_map = if (has_country) plotly::plotly_build(census_country_map(country$countries, compact = phone)),
         country_bar = if (has_country) plotly::plotly_build(census_country_bar(country$countries, top = if (phone) 10L else 12L,
                                                                                 compact = phone)))
  })
}

#' Species panel data (rows of the species' collection, QC grades), once per process and species
#' @param metadata sample metadata
#' @param species character(1)
#' @param collections character, collection names of the app
#' @param key census_key()
#' @return list(collection, experiment (or NULL), rows, grades (data.table year, grade, n or NULL))
#' @keywords internal
census_species_data <- function(metadata, species, collections, key = census_key(metadata)) {
  census_memo(paste("species", key, species, paste(collections, collapse = ",")), {
    col <- rc_organism_collection(species, collections)
    df <- if (is.null(col)) NULL else tryCatch(rc_read_experiment(col, validate = FALSE, output.env = new.env()),
                                               error = function(e) NULL)
    runs <- if (is.null(df)) NULL else tryCatch(qc_collection_runs(df)$Run, error = function(e) NULL)
    rows <- census_species_rows(metadata, species, runs)
    grades <- NULL
    tab <- if (is.null(df)) NULL else tryCatch(qc_collection_data(df)$table, error = function(e) NULL)
    if (!is.null(tab) && "grade" %in% names(tab)) {
      d <- data.table::data.table(year = suppressWarnings(as.integer(rows$YEAR)),
                                  grade = as.character(tab$grade)[match(rows$Run, tab$Run)])
      d[is.na(grade), grade := "not graded"]
      d <- d[!is.na(year), .(n = .N), by = .(year, grade)]
      if (nrow(d) && !all(d$grade == "not graded")) grades <- d
    }
    list(collection = col, experiment = df, rows = rows, grades = grades)
  })
}

#' Species panel tables and plots for one species, label column and device (once per process)
#' @inheritParams census_species_data
#' @param by label column (TISSUE, CELL_LINE, FRACTION)
#' @param phone logical(1)
#' @param ns_prefix module namespace prefix
#' @return list(label_all, label_tab, cross, labels, inhibitor, cross_plot, grades_plot; plots NULL when empty)
#' @keywords internal
census_species_plots <- function(metadata, species, by, collections, phone = FALSE, ns_prefix = "census-",
                                 key = census_key(metadata)) {
  census_memo(paste("species_plots", key, species, by, isTRUE(phone), ns_prefix, paste(collections, collapse = ",")), {
    sd <- census_species_data(metadata, species, collections, key)
    rows <- sd$rows
    top_n <- if (phone) 15L else 20L
    label_all <- census_counts(rows, by)
    label_tab <- utils::head(label_all, top_n)
    inhibitor_tab <- utils::head(census_counts(rows, "INHIBITOR"), 10L)
    cross <- census_cross(rows, by, "INHIBITOR", top_rows = if (phone) 10L else 15L, top_cols = if (phone) 4L else 6L)
    build <- function(ok, p) if (ok) plotly::plotly_build(p)
    list(top_n = top_n, label_all = label_all, label_tab = label_tab, cross = cross,
         labels = build(nrow(label_tab) > 0L, census_bar_plot(label_tab, paste0(ns_prefix, "labels"), compact = phone)),
         inhibitor = build(nrow(inhibitor_tab) > 0L, census_bar_plot(inhibitor_tab, paste0(ns_prefix, "inhibitor"),
                                                                     colour = "#2a78d6", compact = phone)),
         cross_plot = build(nrow(rows) > 0L, census_cross_plot(cross, paste0(ns_prefix, "cross"), compact = phone)),
         grades_plot = build(!is.null(sd$grades), census_grade_plot(sd$grades)))
  })
}

#' Pre-render the Atlas in numbers page once per process (app start)
#'
#' Computes census_tables(), the country counts and the default plots (desktop and phone) and the species
#' panel of the default species, so the first visitor of the page does not wait for them.
#' @inheritParams census_species_data
#' @param experiments experiment catalog
#' @param by_default default label column of the species panel
#' @param ns_prefix module namespace prefix of the page ("census-")
#' @return invisible(seconds used)
#' @keywords internal
census_prerender <- function(metadata, experiments = NULL, collections = character(), by_default = "TISSUE",
                             ns_prefix = "census-") {
  t0 <- Sys.time()
  rc_init_run_steps(census_prerender_steps(metadata, experiments, collections, by_default, ns_prefix))
  invisible(as.numeric(Sys.time() - t0, units = "secs"))
}

#' Steps of census_prerender() (rc_init_step(steps =)): tables + desktop plots, desktop species panel, phone
#' plots, phone species panel; the deferred start-up item runs one per queue turn
#' @inheritParams census_prerender
#' @return rc_init_steps() list
#' @keywords internal
census_prerender_steps <- function(metadata, experiments = NULL, collections = character(), by_default = "TISSUE",
                                   ns_prefix = "census-") {
  s <- new.env(parent = emptyenv())
  prep <- function() {
    s$metadata <- data.table::as.data.table(metadata)
    s$key <- census_key(s$metadata, experiments)
    NULL
  }
  default <- function(phone) function() {
    s$d <- census_default_plots(s$metadata, experiments, phone, ns_prefix)
    NULL
  }
  species <- function(phone) function() {
    sp <- s$d$tabs$species$species[1]
    if (!is.na(sp)) census_species_plots(s$metadata, sp, by_default, collections, phone, ns_prefix, s$key)
    NULL
  }
  rc_init_steps(prep, default(FALSE), species(FALSE), default(TRUE), species(TRUE))
}

#' Distinct runs, species and studies of a metadata scope (QA 2026-12-14 #18)
#'
#' The sets behind the totals of a page: runs = distinct Run, species = rc_home_host(ScientificName),
#' studies = distinct BioProject (else study_accession); NA and empty values are not members.
#' @param metadata sample metadata or NULL
#' @param species character or NULL: keep only the rows of these (home page) species
#' @return list(runs, species, studies): sorted character vectors
#' @keywords internal
census_scope_sets <- function(metadata, species = NULL) {
  empty <- list(runs = character(), species = character(), studies = character())
  if (is.null(metadata) || !nrow(metadata)) return(empty)
  sp <- if ("ScientificName" %in% names(metadata)) rc_home_host(metadata$ScientificName) else rep(NA_character_, nrow(metadata))
  study_col <- rc_study_column(metadata)
  st <- if (is.null(study_col)) rep(NA_character_, nrow(metadata)) else as.character(metadata[[study_col]])
  run <- if ("Run" %in% names(metadata)) as.character(metadata$Run) else rep(NA_character_, nrow(metadata))
  keep <- if (is.null(species)) rep(TRUE, nrow(metadata)) else sp %in% species
  clean <- function(x) sort(unique(x[!is.na(x) & nzchar(x)]))
  list(runs = clean(run[keep]), species = clean(sp[keep]), studies = clean(st[keep]))
}

#' Compare two scopes by set difference (no nesting assumed)
#'
#' @param a,b census_scope_sets() lists
#' @param names character(2), scope names
#' @return data.table(what, <a>, <b>, both, only_<a>, only_<b>): counts per runs / species / studies.
#'  The attribute "ids" holds data.table(what, scope, id) of the members in only one scope.
#' @keywords internal
census_scope_diff <- function(a, b, names = c("a", "b")) {
  what <- c(runs = "libraries (runs)", species = "species", studies = "studies")
  rows <- lapply(names(what), function(k) {
    x <- unique(a[[k]]); y <- unique(b[[k]])
    list(what = what[[k]], n_a = length(x), n_b = length(y), both = length(intersect(x, y)),
         only_a = setdiff(x, y), only_b = setdiff(y, x))
  })
  out <- data.table::data.table(what = vapply(rows, `[[`, "", "what"),
                                n_a = vapply(rows, `[[`, 0L, "n_a"), n_b = vapply(rows, `[[`, 0L, "n_b"),
                                both = vapply(rows, `[[`, 0L, "both"),
                                only_a = vapply(rows, function(r) length(r$only_a), 0L),
                                only_b = vapply(rows, function(r) length(r$only_b), 0L))
  data.table::setnames(out, c("n_a", "n_b", "only_a", "only_b"),
                       c(names[1], names[2], paste0("only_", names[1]), paste0("only_", names[2])))
  ids <- data.table::rbindlist(lapply(rows, function(r) data.table::data.table(
    what = r$what, scope = c(rep(paste("only", names[1]), length(r$only_a)), rep(paste("only", names[2]), length(r$only_b))),
    id = c(r$only_a, r$only_b))))
  data.table::setattr(out, "ids", ids)
  out
}

#' Home tree scope vs Atlas in numbers scope (QA 2026-12-14 #18)
#'
#' Home tree totals count the sample-sheet libraries of species that have an experiment in this app
#' (rc_home_catalog(): the tree is drawn from the experiment catalog); Atlas in numbers counts the whole
#' curated sample sheet. Both scopes and their set differences, once per process.
#' @param metadata sample metadata
#' @param experiments experiment catalog (columns name, organism) or NULL
#' @return list(home, atlas (census_scope_sets()), diff (census_scope_diff(), names "home", "atlas"))
#' @keywords internal
census_scope_reconcile <- function(metadata, experiments = NULL) {
  census_memo(paste0("scope_", census_key(metadata, experiments)), {
    home_species <- if (!is.null(experiments) && "organism" %in% names(experiments))
      unique(rc_home_host(experiments$organism)) else character()
    home <- census_scope_sets(metadata, species = home_species)
    atlas <- census_scope_sets(metadata)
    list(home = home, atlas = atlas, diff = census_scope_diff(home, atlas, c("home", "atlas")))
  })
}

#' Text of the scope reconciliation (one sentence per measure with differences)
#' @param diff census_scope_diff(..., names = c("home", "atlas"))
#' @return character
#' @keywords internal
census_scope_text <- function(diff) {
  fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
  if (!nrow(diff) || all(diff$only_home == 0L & diff$only_atlas == 0L))
    return("Both scopes hold the same runs, species and studies.")
  vapply(seq_len(nrow(diff)), function(i) sprintf("%s: Home %s, Atlas %s; %s in both, %s only on Home, %s only here.",
    diff$what[i], fmt(diff$home[i]), fmt(diff$atlas[i]), fmt(diff$both[i]), fmt(diff$only_home[i]), fmt(diff$only_atlas[i])),
    character(1))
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
  spin <- function(x) rc_spinner(x, color = "#218477", type = 7, size = 0.5, proxy.height = "160px")
  shiny::tabPanel(title = "Atlas in numbers", value = "census", icon = shiny::icon("chart-column"),
    rc_pages_style(),
    shiny::div(class = "rc-page rc-census",
      shiny::tags$h2(class = "rc-page-title", "Atlas in numbers"),
      shiny::p(class = "rc-page-sub", "What is in the atlas. Every count is given as libraries and studies: the study is the unit of ",
               "replication. Click a species, bar or cell to open those libraries in Select."),
      shiny::uiOutput(ns("tiles")),
      shiny::uiOutput(ns("scope")),
      shiny::div(class = "rc-grid",
        card("rc-col-6", "Growth: Ribo-seq libraries per publication year", spin(plotly::plotlyOutput(ns("growth"), height = "340px")),
             export = rc_export_ui(ns("export_growth")), note = "Stacked by clade (colours as on the Home tree). Year = publication year of the study."),
        card("rc-col-6", "Species (area = libraries)", spin(plotly::plotlyOutput(ns("species_map"), height = "340px")),
             export = rc_export_ui(ns("export_species")), note = "Click a clade to zoom, a species to open it in Select.")),
      shiny::div(class = "rc-grid", style = "margin-top:16px;",
        card("rc-col-8", "Public Ribo-seq libraries by country of the depositing laboratory",
             spin(plotly::plotlyOutput(ns("country_map"), height = "auto")), export = rc_export_ui(ns("export_country")),
             note = shiny::textOutput(ns("country_note"), inline = TRUE)),
        card("rc-col-4", "Top countries", spin(plotly::plotlyOutput(ns("country_bar"), height = "auto")),
             note = "Bar label: libraries \u00b7 studies (BioProjects).")),
      shiny::div(class = "rc-card", style = "margin-top:16px;",
        shiny::div(class = "rc-card-head",
          shiny::div(class = "rc-inline-select",
            shiny::tags$label(`for` = ns("species"), class = "rc-card-title", style = "margin:0;", "Species"),
            shiny::selectInput(ns("species"), NULL, choices = NULL, selectize = FALSE, width = "auto"),
            shiny::tags$label(`for` = ns("by"), class = "rc-card-title", style = "margin:0 0 0 10px;", "Label"),
            shiny::selectInput(ns("by"), NULL, choices = c(Tissue = "TISSUE", `Cell line` = "CELL_LINE", Fraction = "FRACTION"),
                               selectize = FALSE, width = "auto")),
          # link audit 2026-12-16: the facet link (species + label) in the shared Copy link module
          app_share_link_ui(ns("share"), label = "Copy link"),
          shiny::uiOutput(ns("species_note"), inline = TRUE))),
      shiny::div(class = "rc-grid",
        card("rc-col-7", shiny::textOutput(ns("label_title"), inline = TRUE), spin(plotly::plotlyOutput(ns("labels"), height = "auto")),
             # QA round 2, item 19: each per-species chart names its own export (or says it has none)
             export = rc_export_ui(ns("export_labels"), label = "Download label counts"),
             note = shiny::textOutput(ns("label_note"), inline = TRUE)),
        shiny::div(class = "rc-col-5", style = "display:flex;flex-direction:column;gap:16px;min-width:0;",
          card("", "Translation inhibitor", spin(plotly::plotlyOutput(ns("inhibitor"), height = "auto")),
               export = rc_export_ui(ns("export_inhibitor"), label = "Download inhibitor counts"),
               note = "Harmonised across studies; \"(not stated)\" = no inhibitor label in the sample sheet."),
          card("", "QC grade share by publication year", shiny::uiOutput(ns("grade_box")))),
        card("rc-col-12", shiny::textOutput(ns("cross_title"), inline = TRUE), spin(plotly::plotlyOutput(ns("cross"), height = "auto")),
             export = rc_export_ui(ns("export_cross")),
             note = "Cell text: libraries (studies; on phones libraries only, studies on tap). Colour: libraries, log scale. A cell with many libraries from one study is one experiment, not broad evidence."))))
}

census_share_url <- function(host, species, by) {
  paste0(host, "/?census_species=", utils::URLencode(species, reserved = TRUE),
         "&census_by=", utils::URLencode(by, reserved = TRUE), "#census")
}

#' Values of a census link (census_species / census_by) that the page does not offer (link audit 2026-12-16)
#' @param query named list, the start query
#' @param species character, species of the census
#' @return character labels, empty when all values are offered or the link has none
#' @keywords internal
census_share_unmatched <- function(query, species) {
  sp <- query[["census_species"]]; by <- query[["census_by"]]
  c(if (is.character(sp) && length(sp) == 1L && nzchar(sp) && !sp %in% species) paste("species", sp),
    if (is.character(by) && length(by) == 1L && nzchar(by) && !by %in% c("TISSUE", "CELL_LINE", "FRACTION")) paste("label", by))
}

census_share_settings <- function(query, species) {
  valid <- function(x, choices) if (is.character(x) && length(x) == 1L && x %in% choices) x
  list(species = valid(query[["census_species"]], species),
       by = valid(query[["census_by"]], c("TISSUE", "CELL_LINE", "FRACTION")))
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
    fmt <- function(x) format(x, big.mark = ",", trim = TRUE)
    phone <- rc_session_is_cellphone(session)
    # pre-rendered once per process (census_prerender() at app start); outputs bindCache'd in the app cache
    key <- census_key(metadata, experiments)
    pre <- census_default_plots(metadata, experiments, phone, ns(""))
    tabs <- pre$tabs
    country <- pre$country
    ck <- function(...) shiny::bindCache(..., key, phone, ns(""))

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
    }) |> ck("tiles")
    # QA 2026-12-14 #18: name the scope of the totals and reconcile them with the Home tree by set differences
    output$scope <- shiny::renderUI({
      rec <- census_scope_reconcile(metadata, experiments)
      d <- rec$diff; ids <- attr(d, "ids")
      h <- d[match(c("libraries (runs)", "species", "studies"), d$what)]
      show_ids <- function(sc) {
        x <- ids[ids$scope == sc]
        if (!nrow(x)) return(NULL)
        lapply(unique(x$what), function(w) {
          v <- x$id[x$what == w]
          shiny::tags$li(shiny::tags$b(sprintf("%s %s: ", sc, w)), paste(utils::head(v, 50), collapse = ", "),
            if (length(v) > 50) sprintf(" \u2026 (+%s; full list in the download)", fmt(length(v) - 50)))
        })
      }
      shiny::div(class = "rc-card-note rc-census-scope", style = "margin:4px 0 12px;",
        shiny::tags$b("Scope: curated sample sheet"), " (every public library with curated metadata, whether or not its species has an experiment in this app). ",
        "The Home tree counts only species with an experiment in this app: ",
        sprintf("%s libraries \u00b7 %s species \u00b7 %s studies.", fmt(h$home[1]), fmt(h$home[2]), fmt(h$home[3])),
        shiny::tags$details(class = "rc-census-scope-diff",
          shiny::tags$summary("Why do the Home and Atlas totals differ?"),
          shiny::tags$ul(lapply(census_scope_text(d), shiny::tags$li)),
          shiny::tags$ul(show_ids("only atlas"), show_ids("only home")),
          shiny::downloadLink(ns("scope_download"), "Download the runs, species and studies in only one scope (CSV)")))
    }) |> ck("scope")
    output$scope_download <- shiny::downloadHandler(
      filename = function() "ribocrypt_atlas_scope_differences.csv",
      content = function(file) {
        rec <- census_scope_reconcile(metadata, experiments)
        con <- file(file, "w"); on.exit(close(con))
        writeLines(paste("#", c("Home tree scope: sample-sheet rows of species with an experiment in this app",
                                "Atlas in numbers scope: the whole curated sample sheet",
                                "Set differences (no nesting assumed); studies = BioProject, else study_accession")), con)
        utils::write.csv(attr(rec$diff, "ids"), con, row.names = FALSE)
      })
    output$growth <- rc_render_plotly(pre$growth) |> ck("growth")
    output$species_map <- rc_render_plotly(pre$species_map) |> ck("species_map")

    # countries (pre-made per-study table joined to the loaded metadata)
    output$country_map <- rc_render_plotly({
      shiny::validate(shiny::need(!is.null(pre$country_map), "No country table for these libraries."))
      pre$country_map
    }) |> ck("country_map")
    output$country_bar <- rc_render_plotly({
      shiny::validate(shiny::need(!is.null(pre$country_bar), "No country table for these libraries."))
      pre$country_bar
    }) |> ck("country_bar")
    output$country_note <- shiny::renderText(sprintf(paste0(
      "%s in %d countries. Country of the laboratory that deposited the study (GEO contact, BioProject / ENA / SRA ",
      "submitter, else first author's affiliation). Not resolved: %s. Colour: libraries, log scale."),
      rc_n_label(sum(country$countries$libraries), sum(country$countries$studies)), nrow(country$countries),
      rc_n_label(country$unresolved$libraries, country$unresolved$studies))) |> ck("country_note")

    # The root session keeps the initial query even when lazy navigation rewrites the URL.
    shared <- census_share_settings(session$userData$rc_url_query, tabs$species$species)
    if (!is.null(shared$by)) shiny::updateSelectInput(session, "by", selected = shared$by)
    # link audit 2026-12-16: a link value that is not offered is reported, never shown as the link's facet
    bad <- census_share_unmatched(session$userData$rc_url_query, tabs$species$species)
    if (length(bad)) shiny::showNotification(paste0("This link's ", paste(bad, collapse = ", "),
      " is not available here: the page shows another facet than the link's."), type = "warning", duration = 15)
    # the facet link (census_share_url()) through the shared Copy link module: visible, selectable link field
    app_share_link_server("share", url = shiny::reactive({
      sp <- input$species
      if (is.character(sp) && length(sp) == 1L && nzchar(sp)) census_share_url(getHostFromURL(session), sp, by())
    }))
    # species panel
    shiny::observe({
      sp <- tabs$species
      active <- tryCatch(as.character(BiocGenerics::organism(collection())), error = function(e) NULL)
      current <- shiny::isolate(input$species)
      selected <- if (!is.null(shared$species)) shared$species else if (!is.null(current) && nzchar(current) && current %in% sp$species) current else
        if (!is.null(active) && active %in% sp$species) active else sp$species[1]
      shared$species <<- NULL
      shiny::updateSelectInput(session, "species", selected = selected,
                               choices = stats::setNames(sp$species, sprintf("%s (%s)", sp$species, fmt(sp$libraries))))
    })
    # species panel data and plots: once per process and species / label column (census_species_plots())
    sp_data <- shiny::reactive({
      shiny::req(input$species %in% tabs$species$species)
      census_species_data(metadata, input$species, collections, key)
    })
    sp_collection <- shiny::reactive(sp_data()$collection)
    sp_experiment <- shiny::reactive(sp_data()$experiment)
    sp_rows <- shiny::reactive(sp_data()$rows)
    by <- shiny::reactive(if (isTRUE(input$by %in% c("TISSUE", "CELL_LINE", "FRACTION"))) input$by else "TISSUE")
    by_label <- shiny::reactive(c(TISSUE = "Tissue", CELL_LINE = "Cell line", FRACTION = "Fraction")[[by()]])
    sp_plots <- shiny::reactive({
      shiny::req(input$species %in% tabs$species$species)
      census_species_plots(metadata, input$species, by(), collections, phone, ns(""), key)
    })
    top_n <- if (phone) 15L else 20L
    label_all <- shiny::reactive(sp_plots()$label_all)
    label_tab <- shiny::reactive(sp_plots()$label_tab)
    cross <- shiny::reactive(sp_plots()$cross)
    sk <- function(...) ck(..., input$species, by())

    output$species_note <- shiny::renderUI({
      rows <- sp_rows(); col <- sp_collection()
      k <- data.table::uniqueN(rows[[rc_study_column(rows)]])
      shiny::tags$span(class = "rc-card-note", style = "margin:0;",
        if (is.null(col)) paste0(rc_n_label(nrow(rows), k), " in the sample sheet; no collection in the app (bars cannot be opened in Select).")
        else paste0(rc_n_label(nrow(rows), k), " in collection ", col, "."))
    }) |> sk("species_note")
    output$label_title <- shiny::renderText(sprintf("%s (top %d)", by_label(), min(top_n, nrow(label_all())))) |> sk("label_title")
    output$label_note <- shiny::renderText({
      census_label_note(label_all(), tolower(by_label()), top_n)
    }) |> sk("label_note")
    output$cross_title <- shiny::renderText(sprintf("%s × inhibitor", by_label())) |> sk("cross_title")
    output$labels <- rc_render_plotly({
      shiny::validate(shiny::need(!is.null(sp_plots()$labels), "No libraries for this species."))
      sp_plots()$labels
    }) |> sk("labels")
    output$inhibitor <- rc_render_plotly({
      shiny::validate(shiny::need(!is.null(sp_plots()$inhibitor), "No libraries for this species."))
      sp_plots()$inhibitor
    }) |> sk("inhibitor")
    output$cross <- rc_render_plotly({
      shiny::validate(shiny::need(!is.null(sp_plots()$cross_plot), "No libraries for this species."))
      sp_plots()$cross_plot
    }) |> sk("cross")
    grades <- shiny::reactive(sp_data()$grades)
    output$grade_box <- shiny::renderUI({
      if (is.null(grades())) return(shiny::p(class = "rc-card-note",
        "No QC grades for this species (grades need the collection's frame table; Ribo-seq only)."))
      shiny::tagList(plotly::plotlyOutput(ns("grades"), height = "300px"),
        shiny::p(class = "rc-card-note", "Ribo-seq libraries of the collection. Grade rules: QC page. Hover for the number of libraries per year. No download for this chart (per-library grades: QC page)."))
    }) |> ck("grade_box", input$species)
    output$grades <- rc_render_plotly(shiny::req(sp_plots()$grades_plot)) |> ck("grades", input$species)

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
    rc_export_server("export_country", plot_id = ns("country_map"),
                     data = shiny::reactive(rbind(country$countries, data.table::data.table(iso3 = "unknown", country = "not resolved",
                       libraries = country$unresolved$libraries, studies = country$unresolved$studies))),
                     provenance = prov(function() "Ribo-seq libraries and studies per country of the depositing laboratory (counts)."),
                     filename = shiny::reactive("ribocrypt_atlas_countries"))
    rc_export_server("export_labels", plot_id = ns("labels"), data = label_all,
                     provenance = prov(function() sprintf("Libraries and studies per %s label (counts; curated sample sheet).", tolower(by_label())), species = TRUE),
                     filename = shiny::reactive(paste0("ribocrypt_atlas_", gsub(" ", "_", input$species), "_", tolower(by()))),
                     runs = shiny::reactive(census_run_list(sp_rows(), by())))
    rc_export_server("export_inhibitor", plot_id = ns("inhibitor"), data = shiny::reactive(census_counts(sp_rows(), "INHIBITOR")),
                     provenance = prov(function() "Libraries and studies per translation inhibitor label (counts; harmonised across studies).", species = TRUE),
                     filename = shiny::reactive(paste0("ribocrypt_atlas_", gsub(" ", "_", input$species), "_inhibitor")),
                     runs = shiny::reactive(census_run_list(sp_rows(), "INHIBITOR")))
    rc_export_server("export_cross", plot_id = ns("cross"),
                     data = shiny::reactive({
                       cr <- cross()
                       d <- data.table::as.data.table(as.table(cr$libraries))
                       data.table::setnames(d, c(by(), "INHIBITOR", "libraries"))
                       d[, studies := as.vector(cr$studies)]
                       d
                     }),
                     provenance = prov(function() sprintf("Libraries and studies per %s label and inhibitor (counts).", tolower(by_label())), species = TRUE),
                     filename = shiny::reactive(paste0("ribocrypt_atlas_", gsub(" ", "_", input$species), "_", tolower(by()), "_x_inhibitor")),
                     runs = shiny::reactive(census_run_list(sp_rows(), c(by(), "INHIBITOR"))))
    list(select_request = shiny::reactive(select_request()))
  })
}
