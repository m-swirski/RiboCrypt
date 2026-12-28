# Study card (phase 3, design_features/SPECS.md item 5): a one-screen summary of a study above the
# Data > Studies table: who / when / ids, design table (libraries per label), QC grade strip and
# "use this study as the selection, split by <column>". Counts only; no statistics. Cells of the
# design table with one library are marked "no replicate". RNA-seq and Ribo-seq of one study are
# NOT called pairs (pairs come from the source design). Built from the app's public sample metadata
# only: experiments without metadata rows (e.g. local projects) get no card.

#' Fields that can describe the design of a study (column -> label)
#' @keywords internal
study_design_fields <- function() {
  c(CONDITION = "Condition", INHIBITOR = "Inhibitor", GENE = "Gene", TIMEPOINT = "Timepoint", TISSUE = "Tissue",
    CELL_LINE = "Cell line", FRACTION = "Fraction", BATCH = "Batch", REPLICATE = "Replicate")
}

#' Display name of a library type
#' @keywords internal
study_libtype_label <- function(x) {
  map <- c(RFP = "Ribo-seq", RNA = "RNA-seq", `RNA-seq` = "RNA-seq", disome = "Disome", SSU = "SSU (40S)", LSU = "LSU",
           CAGE = "CAGE", TI = "TI-seq", QTI = "QTI-seq")
  ifelse(x %in% names(map), map[x], x)
}

#' Species key of an organism name ("Homo sapiens", "homo_sapiens" -> "homo_sapiens")
#' @keywords internal
rc_species_key <- function(x) {
  k <- gsub("[^a-z0-9]+", "_", tolower(trimws(as.character(x))))
  gsub("^_+|_+$", "", k)
}

#' Canonical key of a library type
#'
#' The sheets spell a library type in more than one way ("disome", "Disome", "disome-seq", "40S"), so
#' library types are only ever compared through this key. A missing / NA / empty type has no key
#' (NA_character_) and is never treated as a modality (nightly QA review 2026-12-27: "disome-seq"
#' dropped out of the disome experiment, and a missing type passed the modality filter untouched).
#' @param x character / factor (LIBRARYTYPE or a modality suffix)
#' @return character, upper case ("RFP", "RNA", "DISOME", "SSU", ...), NA where unknown or missing
#' @keywords internal
study_libtype_key <- function(x) {
  k <- toupper(trimws(as.character(x)))
  k[is.na(k) | !nzchar(k) | k == "NA"] <- NA_character_
  k <- sub("[-_ ]?SEQ$", "", k)
  k[k %in% c("RPF", "RIBO", "RIBOSOME", "MONOSOME", "80S")] <- "RFP"
  k[k %in% c("MRNA", "TOTAL RNA", "TOTALRNA")] <- "RNA"
  k[k %in% "DI"] <- "DISOME"
  k[k %in% "TRI"] <- "TRISOME"
  k[k %in% c("40S", "TCP")] <- "SSU"
  k[k %in% "60S"] <- "LSU"
  k
}

#' Modality suffixes of an experiment name and the library type each one holds
#'
#' The pipeline names the Ribo-seq (monosome) experiment of a study "<accession>-<organism>" and every
#' other modality "<accession>-<organism>_<suffix>". Matched case-insensitively ("_SSU" and "_ssu" are
#' the same experiment).
#' @return named list(suffix = library type key)
#' @keywords internal
study_modality_types <- function() {
  list("RNA-seq" = "RNA", "RNA" = "RNA", "disome" = "DISOME", "trisome" = "TRISOME", "SSU" = "SSU",
       "LSU" = "LSU", "CAGE" = "CAGE", "TI" = "TI", "QTI" = "QTI")
}

#' Is an experiment name a private (local pipeline) experiment
#' @keywords internal
rc_is_local_experiment <- function(name) grepl("^local[_-]|[_-]local([_-]|$)", name, ignore.case = TRUE)

#' Parts of an experiment name
#'
#' Experiments are named "<study accession>-<organism>[_<modality>]". The accession is the study
#' accession of the curated sheet: a GEO series, a BioProject or an SRA study (not always the
#' BioProject). No modality suffix = the Ribo-seq (RFP) experiment of the study.
#' @param name character(1)
#' @return list(study, organism (with "_" for " ", "" when the name has none),
#' libtype (canonical library type key of the suffix, study_libtype_key(); character(0) without a
#' modality suffix, i.e. the study's Ribo-seq experiment))
#' @keywords internal
study_name_parts <- function(name) {
  map <- study_modality_types()
  names(map) <- toupper(names(map))
  hit <- regmatches(name, regexpr(paste0("_(", paste(names(map), collapse = "|"), ")$"), name, ignore.case = TRUE))
  rest <- if (length(hit) && nzchar(hit)) substr(name, 1L, nchar(name) - nchar(hit)) else name
  key <- if (length(hit) && nzchar(hit)) toupper(sub("^_", "", hit)) else ""
  list(study = sub("-.*$", "", rest),
       organism = if (grepl("-", rest, fixed = TRUE)) sub("^[^-]*-", "", rest) else "",
       libtype = if (nzchar(key)) map[[key]] else character())
}

#' Metadata rows of a study
#'
#' A bare study id (a BioProject, a GEO series or an SRA study, as typed in the search) gives every
#' row of that study. An experiment name ("PRJNA1032593-homo_sapiens", "GSE145723-homo_sapiens_disome")
#' is resolved through study_name_parts(): its accession is matched against every study id column (a
#' GEO-named experiment has a different BioProject), and the species (study_organism_hit()) and the
#' library type (study_libtype_hit()) of that experiment are then **enforced** - a mismatch gives zero
#' rows (the "not in the curated sheet" card), never the rows of another species or modality of the
#' same accession. Ids are compared case-insensitively and an empty / NA id matches nothing
#' (nightly QA 2026-12-27: a GEO-named row found no rows at all, and a disome row must never show the
#' monosome libraries as its sheet; review of the same day: a species mismatch fell back to every
#' species, a lowercase accession missed every check, and a malformed name matched rows with empty ids).
#' @param study character(1)
#' @param metadata sample metadata
#' @param organism character(1) or NULL
#' @return data.table (zero rows when unknown)
#' @keywords internal
study_card_rows <- function(study, metadata, organism = NULL) {
  metadata <- data.table::as.data.table(metadata)
  empty <- metadata[0]
  if (!is.character(study) || length(study) != 1L || is.na(study) || !nzchar(trimws(study))) return(empty)
  cols <- intersect(c("BioProject", "study_accession", "SRAStudy"), names(metadata))
  if (!length(cols) || !nrow(metadata)) return(empty)
  ids <- lapply(cols, function(cl) toupper(trimws(as.character(metadata[[cl]]))))
  # an id is matched case-insensitively, and an empty / NA id matches nothing (nightly QA review
  # 2026-12-27: "gse145723" missed every check, and a malformed name matched rows with empty ids)
  id_hit <- function(key) Reduce(`|`, lapply(ids, function(v) !is.na(v) & nzchar(v) & v %in% key),
                                rep(FALSE, nrow(metadata)))
  hit <- id_hit(toupper(trimws(study)))
  if (!any(hit)) {
    p <- study_name_parts(study)  # experiment name: <study accession>-<organism>[_<modality>]
    if (!nzchar(p$study)) return(empty)
    hit <- id_hit(toupper(p$study))
    # the species and the library type of an experiment are enforced, never relaxed: a mismatch is
    # no rows (the "not in the curated sheet" card), never the other species / modality of the study
    if (any(hit) && nzchar(p$organism)) hit <- hit & study_organism_hit(metadata, p$organism)
    if (any(hit)) hit <- hit & study_libtype_hit(metadata, p$libtype)
  }
  rows <- metadata[which(hit)]
  if (!is.null(organism) && length(organism) == 1L && !is.na(organism) && nzchar(organism) && nrow(rows))
    rows <- rows[which(study_organism_hit(rows, organism))]
  rows
}

#' Rows whose species is the wanted organism
#'
#' Compared through rc_species_key(), so "Homo sapiens" and "homo_sapiens" are one species. The
#' organism part of an experiment name may carry a reference tag after the species
#' ("homo_sapiens_x_sars_cov2", "homo_sapiens_modalities"), so a wanted organism that extends the row's
#' species at a "_" boundary matches as well; another species never does. Rows whose species cannot be
#' read (no ScientificName column, empty value) match nothing: the app's sample metadata always carries
#' it, and a card of the wrong species is worse than no card (nightly QA review 2026-12-27).
#' @param rows metadata rows
#' @param want character(1) organism ("Homo sapiens" or "homo_sapiens[_<tag>]")
#' @return logical, one per row
#' @keywords internal
study_organism_hit <- function(rows, want) {
  n <- nrow(rows)
  if (!"ScientificName" %in% names(rows)) return(rep(FALSE, n))
  w <- rc_species_key(want)[1]
  k <- rc_species_key(rows$ScientificName)
  ok <- !is.na(k) & nzchar(k) & (k == w | startsWith(w, paste0(k, "_")))
  ok[is.na(ok)] <- FALSE
  ok
}

#' Rows whose library type belongs to an experiment's modality
#'
#' `want` is the library type key of the name's modality suffix (study_name_parts()$libtype), empty for
#' a name without a suffix (the study's Ribo-seq / monosome experiment). Decided and documented at the
#' nightly QA review 2026-12-27:
#' * a suffixed experiment keeps only rows of that library type. A missing LIBRARYTYPE column, or an
#'   NA / empty / unknown type, does **not** pass the filter: the sheet then does not say that the row
#'   belongs to this modality, and showing it would be the silent substitution the card must avoid.
#' * a name without a suffix drops the types that have an experiment of their own (RNA, disome,
#'   trisome, SSU, LSU, CAGE, TI, QTI), so a study's monosome card never lists another modality's
#'   libraries; types that are unknown or missing stay with it (it is the study's default experiment).
#' @param rows metadata rows
#' @param want character, library type keys (character(0) = no modality suffix)
#' @return logical, one per row
#' @keywords internal
study_libtype_hit <- function(rows, want) {
  n <- nrow(rows)
  k <- if ("LIBRARYTYPE" %in% names(rows)) study_libtype_key(rows$LIBRARYTYPE) else rep(NA_character_, n)
  if (length(want)) return(!is.na(k) & k %in% want)
  !(k %in% setdiff(unique(unlist(study_modality_types(), use.names = FALSE)), "RFP"))
}

#' Every study id (BioProject, GEO series, SRA study) carried by a set of metadata rows
#' @param rows metadata rows
#' @return character, upper case, no NA / empty
#' @keywords internal
study_row_ids <- function(rows) {
  cols <- intersect(c("BioProject", "study_accession", "SRAStudy"), names(rows))
  if (!length(cols) || !nrow(rows)) return(character())
  v <- toupper(trimws(unlist(lapply(cols, function(cl) as.character(rows[[cl]])), use.names = FALSE)))
  unique(v[!is.na(v) & nzchar(v)])
}

#' All ids of the study an accession belongs to (the accession itself when it is unknown here)
#' @param study character(1) study accession
#' @param metadata sample metadata
#' @return character, upper case
#' @keywords internal
study_card_aliases <- function(study, metadata) {
  u <- toupper(trimws(study))
  cols <- intersect(c("BioProject", "study_accession", "SRAStudy"), names(metadata))
  if (!length(cols) || !nrow(metadata)) return(u)
  vals <- lapply(cols, function(cl) toupper(trimws(as.character(metadata[[cl]]))))
  hit <- Reduce(`|`, lapply(vals, function(v) !is.na(v) & nzchar(v) & v %in% u), rep(FALSE, nrow(metadata)))
  if (!any(hit)) return(u)
  unique(c(u, study_row_ids(data.table::as.data.table(metadata)[which(hit)])))
}

#' External links of a study, from ids only
#' @param bioproject,study_accession,pubmed character / numeric (NA, "", 0 = missing)
#' @return named character (BioProject, GEO, PubMed), missing ones left out
#' @keywords internal
study_links <- function(bioproject = NA, study_accession = NA, pubmed = NA) {
  ok <- function(x) length(x) == 1L && !is.na(x) && nzchar(as.character(x))
  out <- character()
  if (ok(bioproject) && grepl("^PRJ[EDN][A-Z][0-9]+$", bioproject))
    out["BioProject"] <- paste0("https://www.ncbi.nlm.nih.gov/bioproject/", bioproject)
  if (ok(study_accession) && grepl("^GSE[0-9]+$", study_accession))
    out["GEO"] <- paste0("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=", study_accession)
  pm <- suppressWarnings(as.numeric(as.character(pubmed)))
  if (length(pm) == 1L && !is.na(pm) && pm > 0)
    out[paste("PubMed", format(pm, scientific = FALSE))] <- paste0("https://pubmed.ncbi.nlm.nih.gov/", format(pm, scientific = FALSE))
  out
}

#' Fields that vary within a study: number of labels per field (fields with one label are left out)
#' @param rows metadata rows of the study
#' @return named integer (names = columns), most labels first
#' @keywords internal
study_varying_fields <- function(rows) {
  f <- intersect(names(study_design_fields()), names(rows))
  n <- vapply(f, function(x) {
    v <- trimws(as.character(rows[[x]])); v[is.na(v)] <- ""
    length(unique(v))
  }, integer(1))
  n <- n[n > 1L]
  n[order(-n, match(names(n), names(study_design_fields())))]
}

#' Split fields proposed for "use as selection": 2-12 labels, biological fields first
#' @param rows metadata rows of the study
#' @return character, proposed columns (first = default), possibly empty
#' @keywords internal
study_split_fields <- function(rows, max_levels = 12L) {
  n <- study_varying_fields(rows)
  n <- n[n >= 2L & n <= max_levels & !names(n) %in% c("REPLICATE", "BATCH")]
  prio <- c("CONDITION", "INHIBITOR", "GENE", "TIMEPOINT", "TISSUE", "CELL_LINE", "FRACTION")
  first <- intersect(prio[1:5], names(n))
  first <- first[order(-n[first], match(first, prio))]
  c(first, setdiff(names(n), first))
}

#' Design table: libraries per library type (rows) and label of one field (columns)
#' @param rows metadata rows of the study
#' @param by column name or NULL (one column "All libraries")
#' @return integer matrix with dimnames (library type labels, field labels); empty labels are "(not stated)"
#' @keywords internal
study_design_table <- function(rows, by = NULL) {
  type <- if ("LIBRARYTYPE" %in% names(rows)) study_libtype_label(as.character(rows$LIBRARYTYPE)) else rep("Libraries", nrow(rows))
  col <- if (is.null(by) || !by %in% names(rows)) rep("All libraries", nrow(rows)) else {
    v <- trimws(as.character(rows[[by]])); v[is.na(v) | !nzchar(v)] <- "(not stated)"; v
  }
  tab <- table(type, col)
  m <- matrix(as.integer(tab), nrow = nrow(tab), dimnames = list(rownames(tab), colnames(tab)))
  m[, order(-colSums(m), colnames(m)), drop = FALSE]
}

#' Everything the study card shows
#' @param study character(1) study id or experiment name
#' @param metadata sample metadata
#' @param grades NULL or data.frame(Run, grade[, reasons, frame0_top, psites_unique, psites_all])
#' @param experiments data.table(name, libtypes, samples) of the app's experiments (other modalities) or NULL
#' @param organism character(1) or NULL
#' @param extra NULL or data.table(BioProject, AUTHOR, Study_Pubmed_id): study fields the app's metadata
#' table does not carry (study_card_extra())
#' @param rows NULL, or the exact metadata rows of this experiment from an earlier study_card_rows()
#' call. Grading and the actions (selection, Heatmap, export) reuse the membership of the first lookup
#' instead of looking the rows up again from the canonical id: the card id is the first BioProject of
#' the rows, which is not the experiment (nightly QA review 2026-12-27: a disome card was regraded as
#' the study's monosome runs, and a study spread over two BioProjects lost the runs of the second).
#' @return NULL when the study has no metadata rows, else list(id, organism, author, year, links,
#' rows, n, tissue, cell_line, inhibitor, grades (table of counts), strip (data.table Run, grade, title),
#' varying, split_fields, modalities (data.table name, type, samples))
#' @keywords internal
study_card_data <- function(study, metadata, grades = NULL, experiments = NULL, organism = NULL,
                            extra = study_card_extra(), rows = NULL) {
  rows <- if (is.null(rows)) study_card_rows(study, metadata, organism) else data.table::as.data.table(rows)
  if (!nrow(rows)) return(NULL)
  first <- function(x) { x <- x[!is.na(x) & nzchar(as.character(x))]; if (length(x)) as.character(x[1]) else NA_character_ }
  top <- function(col, k = 3L) {
    if (!col %in% names(rows)) return("")
    v <- trimws(as.character(rows[[col]])); v <- v[!is.na(v) & nzchar(v)]
    if (!length(v)) return("")
    t <- sort(table(v), decreasing = TRUE)
    paste0(paste(utils::head(names(t), k), collapse = ", "), if (length(t) > k) sprintf(" +%d", length(t) - k) else "")
  }
  id <- if ("BioProject" %in% names(rows)) first(rows$BioProject) else study
  if (is.na(id)) id <- study
  org <- if ("ScientificName" %in% names(rows)) first(rows$ScientificName) else NA_character_
  years <- if ("YEAR" %in% names(rows)) sort(unique(stats::na.omit(as.integer(rows$YEAR)))) else integer()
  g <- rep("not graded", nrow(rows))
  title <- as.character(rows$Run)
  if (!is.null(grades) && all(c("Run", "grade") %in% names(grades))) {
    i <- match(rows$Run, as.character(grades$Run))
    gi <- as.character(grades$grade)[i]
    g[!is.na(gi)] <- gi[!is.na(gi)]
    num <- function(col) if (col %in% names(grades)) suppressWarnings(as.numeric(grades[[col]]))[i] else rep(NA_real_, length(i))
    f0 <- num("frame0_top"); ps <- num("psites_unique"); pa <- num("psites_all")
    ps <- ifelse(is.na(ps), pa, ps)
    reasons <- if ("reasons" %in% names(grades)) as.character(grades$reasons)[i] else rep("", length(i))
    title <- paste0(title, " · grade ", g,
                    ifelse(is.na(f0), "", sprintf(" · frame 0 %.0f %%", 100 * f0)),
                    ifelse(is.na(ps), "", paste0(" · ", qc_format_count(ps), " CDS P-sites")),
                    ifelse(is.na(reasons) | !nzchar(reasons), "", paste0("\n", reasons)))
  }
  author <- if ("AUTHOR" %in% names(rows)) first(rows$AUTHOR) else NA_character_
  pubmed <- if ("Study_Pubmed_id" %in% names(rows)) first(rows$Study_Pubmed_id[!rows$Study_Pubmed_id %in% 0]) else NA
  if (!is.null(extra) && "BioProject" %in% names(extra)) {
    e <- extra[BioProject == id]
    if (is.na(author) && "AUTHOR" %in% names(e)) author <- first(e$AUTHOR)
    if (is.na(pubmed) && "Study_Pubmed_id" %in% names(e)) pubmed <- first(e$Study_Pubmed_id[!e$Study_Pubmed_id %in% 0])
  }
  if (is.na(author) && !is.null(experiments) && all(c("name", "author") %in% names(experiments)))
    author <- first(experiments$author[startsWith(experiments$name, paste0(id, "-"))])
  lev <- names(qc_grade_colours())
  strip <- data.table::data.table(Run = as.character(rows$Run), grade = factor(g, levels = lev), title = title)
  data.table::setorder(strip, grade, Run)
  modalities <- NULL
  if (!is.null(experiments) && "name" %in% names(experiments) && nrow(experiments)) {
    # every study id of these rows (a GEO-named experiment has a different BioProject), same species only
    nm <- as.character(experiments$name)
    keep <- toupper(sub("-.*$", "", nm)) %in% study_row_ids(rows) & !rc_is_local_experiment(nm)
    if (!is.na(org) && any(keep)) {
      idx <- which(keep); keep <- rep(FALSE, length(nm))
      keep[idx] <- rc_species_key(vapply(nm[idx], function(x) study_name_parts(x)$organism, character(1),
                                         USE.NAMES = FALSE)) == rc_species_key(org)
    }
    e <- experiments[which(keep)]
    if (nrow(e)) modalities <- data.table::data.table(name = e$name,
      type = vapply(e$libtypes, function(x) paste(study_libtype_label(as.character(unlist(x))), collapse = " + "), character(1)),
      samples = as.integer(e$samples))
  }
  list(id = id, accession = if ("study_accession" %in% names(rows)) first(rows$study_accession) else NA_character_,
       organism = org, author = author,
       year = if (length(years)) paste(unique(range(years)), collapse = "-") else NA_character_,
       links = study_links(id, if ("study_accession" %in% names(rows)) first(rows$study_accession) else NA,
                           pubmed),
       rows = rows, n = nrow(rows), tissue = top("TISSUE"), cell_line = top("CELL_LINE"), inhibitor = top("INHIBITOR"),
       grades = table(strip$grade)[lev], strip = strip, varying = study_varying_fields(rows),
       split_fields = study_split_fields(rows), modalities = modalities)
}

#' Study fields the app's metadata table does not carry (author, PubMed id), one row per BioProject
#'
#' Read once per process from the library QC table (option RiboCrypt.library_qc); NULL without it.
#' @keywords internal
study_card_extra <- function(path = getOption("RiboCrypt.library_qc")) {
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) return(NULL)
  tryCatch(qc_cached_read(path, function(p) {
    cols <- intersect(c("BioProject", "AUTHOR", "Study_Pubmed_id"), names(data.table::fread(p, nrows = 0L)))
    if (!"BioProject" %in% cols) return(NULL)
    tab <- data.table::fread(p, select = cols, showProgress = FALSE)
    tab[!duplicated(BioProject)]
  }, tag = "study_card_extra"), error = function(e) NULL)
}

#' Subset of a study split by one field (the "use as selection" button)
#' @param data study_card_data()
#' @param split column name or NULL / "" (one group)
#' @return rc_subset
#' @keywords internal
study_card_subset <- function(data, split = NULL) {
  has_split <- is.character(split) && length(split) == 1L && nzchar(split) && split %in% names(data$rows)
  label <- paste0(data$id, if (has_split) paste(" by", split))
  x <- rc_subset_from_metadata(data$rows, data$organism, split = if (has_split) split, label = label, source = "metadata")
  # the recipe names every BioProject of the membership (a study can span more than one)
  bp <- if ("BioProject" %in% names(data$rows)) unique(stats::na.omit(as.character(data$rows$BioProject))) else character()
  bp <- bp[nzchar(bp)]
  x$recipe$filters <- list(BioProject = if (length(bp)) bp else data$id)
  x
}

#' QC grades of the libraries of a study (collection QC table; per-sample fallback for collections
#' without a frame table); NULL when the collection cannot be read
#' @param collection character(1) collection name
#' @param runs character
#' @keywords internal
study_card_grades <- function(collection, runs) {
  if (is.null(collection)) return(NULL)
  tryCatch({
    df <- rc_read_experiment(collection, validate = FALSE, output.env = new.env())
    tab <- qc_runs_data(qc_collection_data(df), runs)$table
    cols <- intersect(c("Run", "grade", "reasons", "frame0_top", "psites_unique", "psites_all"), names(tab))
    tab[, ..cols]
  }, error = function(e) NULL)
}

#' Design table as HTML (cells with one library are marked "no replicate")
#' @keywords internal
study_design_ui <- function(m, max_cols = 12L) {
  hidden <- 0L
  if (ncol(m) > max_cols) { hidden <- ncol(m) - max_cols; m <- m[, seq_len(max_cols), drop = FALSE] }
  cell <- function(x) if (x == 0L) shiny::tags$td(class = "rc-num rc-zero", "–") else if (x == 1L)
    shiny::tags$td(class = "rc-num rc-warn-cell", title = "One library: no replicate", "1") else shiny::tags$td(class = "rc-num", x)
  shiny::tagList(
    shiny::div(class = "rc-table-wrap", shiny::tags$table(class = "rc-table",
      shiny::tags$thead(shiny::tags$tr(shiny::tags$th(""), lapply(colnames(m), function(x) shiny::tags$th(class = "rc-num", x)))),
      shiny::tags$tbody(lapply(seq_len(nrow(m)), function(i) shiny::tags$tr(shiny::tags$td(shiny::tags$b(rownames(m)[i])),
                                                                            lapply(m[i, ], cell)))))),
    if (hidden) shiny::p(class = "rc-card-note", sprintf("%d more labels not shown.", hidden)),
    if (any(m == 1L)) shiny::p(class = "rc-card-note", shiny::tags$span(class = "rc-swatch", style = "background:#f3d79b;"),
                               " one library with this label: no replicate."))
}

#' The app's experiment with this exact name (one row of the experiment table) or NULL
#' @param study character(1) experiment name
#' @param experiments data.table(name, ...) of the app's experiments or NULL
#' @keywords internal
study_card_experiment <- function(study, experiments) {
  if (!is.character(study) || length(study) != 1L || is.na(study)) return(NULL)
  if (is.null(experiments) || !"name" %in% names(experiments) || !nrow(experiments)) return(NULL)
  nm <- toupper(trimws(as.character(experiments$name)))   # a link / URL may spell the name in any case
  e <- experiments[which(nm %in% toupper(trimws(study)))]
  if (!nrow(e)) return(NULL)
  e[1]
}

#' Other experiments of the same study and organism that do have curated metadata rows
#' @param study character(1) experiment name
#' @param experiments data.table of the app's experiments or NULL
#' @param metadata sample metadata or NULL
#' @return data.table(name, type, samples) or NULL
#' @keywords internal
study_card_siblings <- function(study, experiments, metadata) {
  if (is.null(metadata) || is.null(experiments) || !"name" %in% names(experiments) || !nrow(experiments)) return(NULL)
  p <- study_name_parts(study)
  if (!nzchar(p$study)) return(NULL)
  # the same study under any of its accessions (GEO / BioProject / SRA), and the same reference: a
  # viral cross or another genome build is a different experiment, not a sibling of this one
  ids <- study_card_aliases(p$study, metadata)
  nm <- as.character(experiments$name)
  keep <- toupper(nm) != toupper(study) & toupper(sub("-.*$", "", nm)) %in% ids & !rc_is_local_experiment(nm)
  if (nzchar(p$organism) && any(keep)) {
    idx <- which(keep); keep <- rep(FALSE, length(nm))
    keep[idx] <- rc_species_key(vapply(nm[idx], function(x) study_name_parts(x)$organism, character(1),
                                       USE.NAMES = FALSE)) == rc_species_key(p$organism)
  }
  e <- experiments[which(keep)]
  if (!nrow(e)) return(NULL)
  e <- e[vapply(as.character(e$name), function(n) nrow(study_card_rows(n, metadata)) > 0L, logical(1))]
  if (!nrow(e)) return(NULL)
  data.table::data.table(name = as.character(e$name),
    type = if ("libtypes" %in% names(e)) vapply(e$libtypes, function(x)
      paste(study_libtype_label(as.character(unlist(x))), collapse = " + "), character(1)) else "Experiment",
    samples = if ("samples" %in% names(e)) as.integer(e$samples) else NA_integer_)
}

#' Card shown when a study id has no rows in the app's curated sample metadata
#'
#' Two different cases, which the message keeps apart (nightly QA 2026-12-27): the id is an experiment
#' this app lists (indexed, but its libraries are not in the public sample sheet - the sheet of a disome /
#' RNA-seq / SSU experiment belongs to another pipeline project), or the id is unknown here. The indexed
#' case names the modality and keeps the actions that need no sample sheet: the source links and an
#' explicit link to the other experiments of the same study (never opened in place of this one).
#' @param study character(1) study id or experiment name
#' @param experiments data.table of the app's experiments or NULL
#' @param metadata sample metadata or NULL
#' @param ns namespace function of the module (for the sibling links)
#' @keywords internal
study_card_missing_ui <- function(study, experiments = NULL, metadata = NULL, ns = identity) {
  e <- study_card_experiment(study, experiments)
  if (is.null(e)) return(shiny::div(class = "rc-card", shiny::div(class = "rc-card-title", "Study card"),
    shiny::p(class = "rc-card-note", sprintf("No curated sample sheet for '%s' in this app.", study)),
    shiny::div(class = "rc-actions", style = "margin-top:14px;",
      shiny::actionButton(ns("close"), "Close", class = "btn btn-outline-secondary btn-sm"))))
  p <- study_name_parts(study)
  type <- if ("libtypes" %in% names(e)) paste(study_libtype_label(as.character(unlist(e$libtypes[[1]]))), collapse = " + ") else ""
  n <- if ("samples" %in% names(e)) as.integer(e$samples)[1] else NA_integer_
  links <- study_links(p$study, p$study)
  sibs <- study_card_siblings(study, experiments, metadata)
  shiny::div(class = "rc-card rc-study-card",
    shiny::div(class = "rc-card-head rc-study-head",
      shiny::div(shiny::tags$h3(study),
                 shiny::div(class = "rc-study-meta",
                            shiny::tags$em(if ("organism" %in% names(e)) as.character(e$organism)[1] else p$organism),
                            if (nzchar(type)) paste0(" · ", type))),
      shiny::div(class = "rc-actions",
        lapply(names(links), function(nn) shiny::tags$a(class = "rc-chip", href = links[[nn]], target = "_blank",
                                                        rel = "noopener", nn, shiny::icon("arrow-up-right-from-square"))))),
    shiny::div(class = "rc-actions", style = "margin-top:8px;",
      if (!is.na(n)) shiny::tags$span(class = "rc-chip", shiny::tags$b(format(n, big.mark = ",")),
                                      if (n == 1L) "library in this experiment" else "libraries in this experiment")),
    shiny::p(class = "rc-card-note", sprintf(
      "This experiment is in the app, but its libraries are not in the app's curated sample sheet%s, so design, QC grades and \"use as selection\" are not available for it here. This is not the same as an unknown study.",
      if (nzchar(type)) sprintf(" (the public sample metadata covers the Ribo-seq libraries; %s samples are curated in their own pipeline project)", type) else "")),
    if (!is.null(sibs)) shiny::tagList(
      shiny::p(class = "rc-card-note", "Other experiments of this study in the app (a different experiment, not this one; studies are not paired by this app):"),
      shiny::div(class = "rc-actions", lapply(seq_len(nrow(sibs)), function(i) shiny::tags$a(
        class = "rc-chip", href = "javascript:void(0)",
        title = paste("Open the study card of", sibs$name[i]),
        onclick = sprintf("Shiny.setInputValue('%s','%s',{priority:'event'})", ns("open_study"), sibs$name[i]),
        sprintf("Open %s (%s, %s libraries)", sibs$name[i], sibs$type[i], format(sibs$samples[i], big.mark = ",")))))),
    # a card without a curated sheet closes like any other card (nightly QA review 2026-12-27)
    shiny::div(class = "rc-actions", style = "margin-top:14px;",
      shiny::actionButton(ns("close"), "Close", class = "btn btn-outline-secondary btn-sm")))
}

#' Study card UI placeholder
#' @keywords internal
study_card_ui <- function(id) {
  ns <- shiny::NS(id)
  shiny::tagList(rc_pages_style(), shiny::uiOutput(ns("card")))
}

#' Study card server
#'
#' @param id module id
#' @param study reactive: NULL or list(id = study id / experiment name, organism = character or NULL)
#' @param metadata sample metadata (public)
#' @param experiments data.table of the app's experiments (other modalities of the study)
#' @param collections character, collection names of the app
#' @return list(select_request, view_request, heatmap_request, closed)
#' @keywords internal
study_card_server <- function(id, study, metadata, experiments = NULL, collections = character()) {
  shiny::moduleServer(id, function(input, output, session) {
    ns <- session$ns
    select_request <- shiny::reactiveVal(NULL)
    view_request <- shiny::reactiveVal(NULL)
    base <- shiny::reactive({
      s <- study()
      if (is.null(s) || is.null(metadata)) return(NULL)
      study_card_data(s$id, metadata, NULL, experiments, s$organism)
    })
    collection <- shiny::reactive(rc_organism_collection(shiny::req(base())$organism, collections))
    data <- shiny::reactive({
      b <- base()
      if (is.null(b)) return(NULL)
      # rows = the membership of the first lookup: grading must not resolve the study id again, or a
      # disome card is regraded as the study's monosome runs (nightly QA review 2026-12-27)
      study_card_data(b$id, metadata, study_card_grades(collection(), b$rows$Run), experiments, b$organism,
                      rows = b$rows)
    })
    split <- shiny::reactive({
      d <- shiny::req(data())
      if (!is.null(input$split) && input$split %in% c("", d$split_fields, names(d$varying))) input$split else d$split_fields[1] %||% ""
    })
    output$card <- shiny::renderUI({
      s <- study()
      if (is.null(s)) return(NULL)
      d <- data()
      if (is.null(d)) return(study_card_missing_ui(s$id, experiments, metadata, ns))
      cols <- qc_grade_colours()
      g <- d$grades[d$grades > 0]
      fields <- study_design_fields()
      choices <- unique(c(d$split_fields, names(d$varying)))
      who <- paste(stats::na.omit(c(d$author, d$year)), collapse = " ")
      shiny::div(class = "rc-card rc-study-card", id = ns("study_card"),
        shiny::div(class = "rc-card-head rc-study-head",
          shiny::div(shiny::tags$h3(d$id), shiny::div(class = "rc-study-meta", shiny::tags$em(d$organism), if (nzchar(who)) paste0(" · ", who))),
          shiny::div(class = "rc-actions",
            lapply(names(d$links), function(n) shiny::tags$a(class = "rc-chip", href = d$links[[n]], target = "_blank", rel = "noopener",
                                                             n, shiny::icon("arrow-up-right-from-square"))),
            # link audit 2026-12-16: a direct link to this study (accession + organism), top right like every Copy link
            app_share_link_ui(ns("share"), label = "Copy study link"),
            rc_export_ui(ns("export"), figure = FALSE))),
        shiny::div(class = "rc-actions", style = "margin-top:8px;",
          shiny::tags$span(class = "rc-chip", shiny::tags$b(format(d$n, big.mark = ",")), if (d$n == 1L) "Ribo-seq library" else "libraries in the sample sheet"),
          if (nzchar(d$tissue) || nzchar(d$cell_line)) shiny::tags$span(class = "rc-chip", title = "Tissue | cell line",
            paste(c(d$tissue, d$cell_line)[nzchar(c(d$tissue, d$cell_line))], collapse = " | ")),
          if (nzchar(d$inhibitor)) shiny::tags$span(class = "rc-chip", paste("inhibitor", d$inhibitor)),
          lapply(names(g), function(x) shiny::tags$span(class = "rc-chip", title = "QC grade (QC page: thresholds)",
            shiny::tags$span(class = "rc-swatch", style = paste0("background:", cols[[x]])), paste(x, g[[x]]))),
          if (!is.null(d$modalities) && nrow(d$modalities) > 1L) lapply(seq_len(nrow(d$modalities)), function(i)
            shiny::tags$span(class = "rc-chip", title = paste("Experiment", d$modalities$name[i], "(same study; not paired by this app)"),
                             sprintf("%s: %d", d$modalities$type[i], d$modalities$samples[i])))),
        shiny::div(class = "rc-study-sections",
          shiny::div(
            shiny::div(class = "rc-card-head",
              shiny::div(class = "rc-card-title", "Design (libraries per label)"),
              if (length(choices)) shiny::div(class = "rc-inline-select", shiny::tags$label(`for` = ns("split"), class = "rc-card-note", style = "margin:0;", "by"),
                shiny::selectInput(ns("split"), NULL, selectize = FALSE, width = "auto",
                  choices = stats::setNames(choices, sprintf("%s (%d)", fields[choices], d$varying[choices])), selected = shiny::isolate(split())))),
            shiny::uiOutput(ns("design"))),
          shiny::div(
            shiny::div(class = "rc-card-title", "Quality (one square per library)"),
            shiny::div(class = "rc-strip", lapply(seq_len(nrow(d$strip)), function(i) shiny::tags$a(
              href = "javascript:void(0)", title = d$strip$title[i], `aria-label` = d$strip$title[i],
              style = paste0("background:", cols[[as.character(d$strip$grade[i])]]),
              onclick = sprintf("Shiny.setInputValue('%s','%s',{priority:'event'})", ns("run"), d$strip$Run[i])))),
            shiny::p(class = "rc-card-note", "Colour = QC grade (A best, D fails; grey = not graded). Click a square for the library's QC page."))),
        shiny::div(class = "rc-actions", style = "margin-top:14px;",
          shiny::uiOutput(ns("use_button"), inline = TRUE),
          shiny::actionButton(ns("heatmap"), "Open in Heatmap", icon = shiny::icon("table-cells"), class = "btn btn-outline-primary btn-sm",
                              title = "Single locus > Heatmap (MegaBrowser) with the libraries of this study as the selection, grouped by the split"),
          shiny::actionButton(ns("qc"), "QC study view", icon = shiny::icon("clipboard-check"), class = "btn btn-outline-primary btn-sm"),
          shiny::actionButton(ns("close"), "Close", class = "btn btn-outline-secondary btn-sm")))
    })
    output$design <- shiny::renderUI({
      d <- shiny::req(data())
      by <- split()
      others <- d$varying[setdiff(names(d$varying), by)]
      shiny::tagList(study_design_ui(study_design_table(d$rows, if (nzchar(by)) by)),
        if (length(others)) shiny::p(class = "rc-card-note", paste0("Other varying fields: ",
          paste(sprintf("%s (%d)", study_design_fields()[names(others)], others), collapse = ", "), ".")),
        shiny::p(class = "rc-card-note", "Labels are the curated sample sheet of this study; CONDITION is free text per study."))
    })
    output$use_button <- shiny::renderUI({
      d <- shiny::req(data())
      by <- split()
      k <- if (nzchar(by)) length(study_card_subset(d, by)$groups) else 1L
      shiny::actionButton(ns("use"), class = "btn btn-primary btn-sm", icon = shiny::icon("arrow-right"),
        if (nzchar(by)) sprintf("Use as selection, split by %s (%d groups)", by, k) else "Use as selection (one group)",
        title = "Open Select with the libraries of this study as the active selection")
    })
    shiny::observeEvent(input$use, {
      d <- shiny::req(data())
      if (is.null(collection())) return(shiny::showNotification("This species has no collection in the app.", type = "warning"))
      select_request(rc_select_request(study_card_subset(d, split()), collection()))
    })
    # "Open in Heatmap": the study as selection in the MegaBrowser (applied by rc_apply_heatmap_request())
    heatmap_request <- shiny::reactiveVal(NULL)
    shiny::observeEvent(input$heatmap, {
      d <- shiny::req(data())
      if (is.null(collection())) return(shiny::showNotification("This species has no collection in the app.", type = "warning"))
      heatmap_request(rc_select_request(study_card_subset(d, split()), collection()))
    })
    shiny::observeEvent(input$qc, {
      d <- shiny::req(data())
      view_request(structure(c(unclass(rc_view_request("qc", study = d$id, organism = d$organism)), list(n = input$qc)),
                             class = "rc_view_request"))
    })
    shiny::observeEvent(input$run, {
      d <- shiny::req(data())
      view_request(structure(c(unclass(rc_view_request("qc", run = input$run, organism = d$organism)), list(n = stats::runif(1))),
                             class = "rc_view_request"))
    })
    app_share_link_server("share", request = shiny::reactive({
      d <- data()
      if (is.null(d)) NULL else study_share_request(d$id, d$organism)
    }))
    rc_export_server("export", plot_id = NULL,
      data = shiny::reactive({
        d <- shiny::req(data())
        merge(d$rows, d$strip[, .(Run, QC_grade = grade)], by = "Run", all.x = TRUE, sort = FALSE)
      }),
      provenance = shiny::reactive({
        d <- shiny::req(data())
        rc_export_provenance(page = "Study card", sentence = paste0("Sample sheet of study ", d$id, " (curated labels) with QC grades."),
                             collection = collection(), organism = d$organism, n_libraries = d$n, n_studies = 1L,
                             request = rc_view_request("data", study = d$id))
      }), filename = shiny::reactive(paste0("ribocrypt_study_", shiny::req(data())$id)))
    # an indexed experiment without a curated sheet links to the other experiments of its study (explicit click)
    study_request <- shiny::reactiveVal(NULL)
    opened <- 0L
    shiny::observeEvent(input$open_study, {
      nm <- as.character(input$open_study)[1]
      e <- study_card_experiment(nm, experiments)
      # n: clicking the same link again is a new request; an identical reactiveVal value would not fire
      # the page observer, so the card would not reopen (nightly QA review 2026-12-27)
      opened <<- opened + 1L
      study_request(list(id = nm, organism = if (!is.null(e) && "organism" %in% names(e)) as.character(e$organism)[1],
                         n = opened))
    })
    list(select_request = shiny::reactive(select_request()), view_request = shiny::reactive(view_request()),
         heatmap_request = shiny::reactive(heatmap_request()), study_request = shiny::reactive(study_request()),
         closed = shiny::reactive(input$close))
  })
}

#' Gene to open a collection's Heatmap on: the wanted gene when the collection has it, else a
#' housekeeping gene, else the first gene of its list
#' @param genes data.table(value = transcript id, label = "SYMBOL-geneid") (get_gene_name_categories())
#' @param preferred character(1) or NULL, a gene label or symbol (the shared gene of the app)
#' @return character(1) gene label, or NULL without genes
#' @keywords internal
study_card_heatmap_locus <- function(genes, preferred = NULL) {
  if (is.null(genes) || !nrow(genes)) return(NULL)
  label <- as.character(genes$label)
  symbol <- toupper(sub("-.*$", "", label))
  if (is.character(preferred) && length(preferred) == 1L && !is.na(preferred) && nzchar(preferred)) {
    hit <- match(preferred, label)
    if (is.na(hit)) hit <- match(toupper(sub("-.*$", "", preferred)), symbol)
    if (!is.na(hit)) return(label[hit])
  }
  hit <- stats::na.omit(match(c("ACTB", "GAPDH", "ACT1", "TDH3", "ACT5C", "ACT-1", "ACTB1", "ACT2"), symbol))
  label[if (length(hit)) hit[1] else 1L]
}

#' Gene list of a collection (memoised per process)
#' @param collection character(1) collection name
#' @keywords internal
study_card_collection_genes <- function(collection) {
  rc_mem_cached("study_card_genes", collection, function()
    tryCatch(get_gene_name_categories(rc_read_experiment(collection, validate = FALSE, output.env = new.env())),
             error = function(e) NULL))
}

#' Apply a study card's "Open in Heatmap" request
#'
#' The MegaBrowser keeps its own collection: when it is on the study's collection the view opens in
#' place (rc_apply_view_request()); otherwise the app is opened on the share link of the view
#' (`collection=` in the URL opens the MegaBrowser on that collection). A selection too large for a
#' link opens in Select instead, with a notice.
#' @param state rc_app_v2_state()
#' @param r rc_select_request() of the card: list(subset, collection)
#' @param session root shiny session
#' @param genes function(collection name) -> gene list
#' @param navigate function(url): opens the link in the browser
#' @return invisibly "view", "link" or "select" (what was done), NULL when nothing
#' @keywords internal
rc_apply_heatmap_request <- function(state, r, session = shiny::getDefaultReactiveDomain(), genes = study_card_collection_genes,
                                     navigate = function(url) session$sendCustomMessage("rc-navigate", url)) {
  if (!is.list(r) || is.null(r$subset) || is.null(r$collection)) return(invisible(NULL))
  locus <- study_card_heatmap_locus(genes(r$collection), shiny::isolate(state$gene())$id)
  to_select <- function(why) {
    shiny::showNotification(paste(why, "The study is opened in Select instead: choose Single locus there."), type = "warning", duration = 8)
    rc_apply_select_request(state, r, session)
    invisible("select")
  }
  if (is.null(locus)) return(to_select("The gene list of this collection could not be read."))
  request <- rc_view_request("single_locus", r$subset, locus = locus, target = "megabrowser")
  open <- shiny::isolate(session$input[["browser_allsamp-dff"]])
  if (identical(open, r$collection)) { rc_apply_view_request(state, request, session); return(invisible("view")) }
  if ("subset_hash" %in% names(app_share_link_query(request, r$collection)))
    return(to_select("This study has too many libraries for a link to the Heatmap of another species."))
  navigate(app_share_link_url(request, collection = r$collection))
  invisible("link")
}

#' "Copy study link" request of a study card (link audit 2026-12-16, share gap 6): Data > Studies with that study's
#' card, keyed to the accession and the organism
#' @param study character(1) accession / experiment name
#' @param organism character(1) or NULL
#' @keywords internal
study_share_request <- function(study, organism = NULL) {
  ok <- function(x) is.character(x) && length(x) == 1L && !is.na(x) && nzchar(x)
  if (!ok(study)) return(NULL)
  rc_view_request("data", study = study, organism = if (ok(organism)) organism)
}
