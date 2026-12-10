# Build the Home page atlas tree (interactive version of the RiboCrypt paper Fig. 1A).
#
# Usage:
#   Rscript build_home_atlas_tree.R <fig1_tree_dir> [<out_dir = inst/home>] [<licences = "CC0,PDM,CC BY">]
# <fig1_tree_dir> is the paper's fig1_tree folder holding data/species_tree_segments.tsv,
# data/species_tree_tips.tsv, data/catalogue_species.tsv, data/phylopic.tsv and the PhyloPic rasters it lists.
#
# Output (in <out_dir>):
#   atlas_tree.json   topology as cladogram segments (depth, tip position), tips with clade, silhouette runs.
#                     Library / study counts are NOT stored: the app joins them from the session's metadata.
#   silhouettes/*.png PhyloPic silhouettes, trimmed and downscaled (alpha only, tinted in the browser)
#   ATTRIBUTION.md    name, author, licence and source URL per shipped image, and the images left out
# Only images whose licence is in <licences> are shipped (default: CC0, public domain mark, CC BY with credit).
# CC BY-SA, NC, ND and unknown licences are left out unless added explicitly.
suppressPackageStartupMessages({ library(data.table); library(jsonlite); library(png) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript build_home_atlas_tree.R <fig1_tree_dir> [out_dir] [licences]")
src <- normalizePath(args[1], mustWork = TRUE)
out <- if (length(args) >= 2) args[2] else "inst/home"
allowed <- if (length(args) >= 3) trimws(strsplit(args[3], ",")[[1]]) else c("CC0", "PDM", "CC BY")
icon_px <- 72L   # longest side of a shipped silhouette (pixels)

# Clade colours of the paper figure (scripts/fig1_tree/07f_species_tree_fig.R)
pal <- c(Mammals = "#c8502c", "Other vertebrates" = "#e6913a", Invertebrates = "#d8b13a", Plants = "#3f9b4f",
         Fungi = "#8b6bb8", Protists = "#4fa6a0", Bacteria = "#2a6fc9", Archaea = "#7a8ca8", mixed = "#8c8c8c")
# Species renamed in the app (species rename 2026-12-08): tips take the new name, the old name stays an alias so
# old experiment names still join. Applied to the paper tables, so it works whether they hold the old or new names.
renamed <- c("Cryptococcus neoformans var. grubii" = "Cryptococcus neoformans", "Zymomonas mobilis ZM4" = "Zymomonas mobilis",
             "Synechocystis" = "Synechocystis pcc6803", "Sars cov2" = "Betacoronavirus pandemicum",
             "Porcine epidemic diarrhea virus" = "Alphacoronavirus porci")
rename_sp <- function(x) { i <- x %in% names(renamed); x[i] <- unname(renamed[x[i]]); x }
# Organism names in the app that are folded into a tree tip (varieties as in the paper catalogue, old names)
aliases <- split(names(renamed), unname(renamed))
# Strain split (2026-12-08): JEC21 became cryptococcus_deneoformans (translon table, 2 RFP libraries), H99 stays
# cryptococcus_neoformans. One tip covers both; the tip's own name comes first so joinTips targets H99 (more libraries).
aliases[["Cryptococcus neoformans"]] <- c(aliases[["Cryptococcus neoformans"]], "Cryptococcus deneoformans")
licence_url <- c("CC0" = "https://creativecommons.org/publicdomain/zero/1.0/",
                 "PDM" = "https://creativecommons.org/publicdomain/mark/1.0/",
                 "CC BY" = "https://creativecommons.org/licenses/by/4.0/ (version as stated on the PhyloPic page)",
                 "CC BY-SA" = "https://creativecommons.org/licenses/by-sa/4.0/ (version as stated on the PhyloPic page)")

d <- file.path(src, "data")
seg <- fread(file.path(d, "species_tree_segments.tsv"))
tip <- fread(file.path(d, "species_tree_tips.tsv"))[order(y)]
cat_sp <- fread(file.path(d, "catalogue_species.tsv"))
pp <- fread(file.path(d, "phylopic.tsv"), sep = "\t")
tip[, sp := rename_sp(sp)]; cat_sp[, sp := rename_sp(sp)]; pp[, species := rename_sp(species)]
stopifnot(all(tip$sp %in% cat_sp$sp), all(seg$group %in% names(pal)))
tip[, group := cat_sp$group[match(sp, cat_sp$sp)]]

# Silhouette runs: neighbouring tips (tree order) that show the same image share one icon
ic <- merge(tip[, .(sp, y)], pp[nzchar(uuid), .(sp = species, uuid, image_title, license, contributor, file)], by = "sp")[order(y)]
ic[, ok := license %in% allowed]
skipped <- ic[ok == FALSE]
ic <- ic[ok == TRUE]
ic[, run := cumsum(c(TRUE, uuid[-1] != uuid[-.N] | diff(y) > 1.5))]
runs <- ic[, .(y = mean(y), species = list(sp), uuid = uuid[1], title = image_title[1], licence = license[1],
               author = contributor[1], file = file[1]), by = run]

# Trim transparent borders and downscale (box average of alpha) to icon_px on the longest side
shrink_icon <- function(f_in, f_out) {
  im <- readPNG(f_in)
  a <- if (length(dim(im)) == 2) 1 - im else im[, , dim(im)[3]]   # grey without alpha: dark = shape
  keep_r <- which(rowSums(a > 0.05) > 0); keep_c <- which(colSums(a > 0.05) > 0)
  a <- a[min(keep_r):max(keep_r), min(keep_c):max(keep_c), drop = FALSE]
  s <- icon_px / max(dim(a)); h <- max(1L, round(nrow(a) * s)); w <- max(1L, round(ncol(a) * s))
  ri <- pmin(nrow(a), floor((seq_len(nrow(a)) - 1) * h / nrow(a)) + 1)
  ci <- pmin(ncol(a), floor((seq_len(ncol(a)) - 1) * w / ncol(a)) + 1)
  rs <- rowsum(a, ri) / as.vector(table(ri))
  o <- t(rowsum(t(rs), ci) / as.vector(table(ci)))
  writePNG(array(c(matrix(0, h, w), o), c(h, w, 2)), f_out)   # grey = black, alpha = shape
  c(w = w, h = h)
}
dir.create(file.path(out, "silhouettes"), showWarnings = FALSE, recursive = TRUE)
old <- list.files(file.path(out, "silhouettes"), pattern = "\\.png$", full.names = TRUE)
dims <- t(vapply(seq_len(nrow(runs)), function(i)
  shrink_icon(file.path(src, runs$file[i]), file.path(out, "silhouettes", paste0(runs$uuid[i], ".png"))), numeric(2)))
stale <- setdiff(basename(old), paste0(runs$uuid, ".png"))
if (length(stale)) file.remove(file.path(out, "silhouettes", stale))
runs[, `:=`(w = dims[, "w"], h = dims[, "h"])]

r4 <- function(x) round(x, 3)
groups <- names(pal)
json <- list(
  version = 1L,
  source = "RiboCrypt paper Fig. 1A: OTOL induced species tree (cladogram, no branch lengths), clade colours, PhyloPic silhouettes",
  n_tips = nrow(tip), gap = 3L, max_depth = max(seg$xend),
  groups = lapply(groups, function(g) list(name = g, colour = unname(pal[g]))),
  tips = lapply(seq_len(nrow(tip)), function(i) {
    x <- list(species = tip$sp[i], y = tip$y[i], group = tip$group[i])
    if (!is.null(aliases[[tip$sp[i]]])) x$aliases <- I(aliases[[tip$sp[i]]])
    x }),
  # segments: x, y, xend, yend (x = depth from the root, y = tip position), group index (0-based in groups)
  segments = lapply(seq_len(nrow(seg)), function(i)
    c(seg$x[i], r4(seg$y[i]), seg$xend[i], r4(seg$yend[i]), match(seg$group[i], groups) - 1L)),
  icons = lapply(seq_len(nrow(runs)), function(i)
    list(file = paste0("silhouettes/", runs$uuid[i], ".png"), y = r4(runs$y[i]), species = I(runs$species[[i]]),
         w = runs$w[i], h = runs$h[i], title = runs$title[i], author = runs$author[i], licence = runs$licence[i]))
)
writeLines(toJSON(json, auto_unbox = TRUE, digits = NA), file.path(out, "atlas_tree.json"))

md <- c("# Silhouettes on the Home page atlas tree", "",
  "Silhouettes from [PhyloPic](https://www.phylopic.org/), trimmed, downscaled and tinted with the clade colour.",
  paste0("Generated by `inst/scripts/build_home_atlas_tree.R`; shipped licences: ", paste(allowed, collapse = ", "),
         ". CC BY images: the licence version is the one stated on each image's PhyloPic page."), "",
  "| Image | Shown for | Author | Licence | Source |", "| --- | --- | --- | --- | --- |",
  sprintf("| %s | %s | %s | [%s](%s) | https://www.phylopic.org/images/%s |", runs$title,
          vapply(runs$species, paste, "", collapse = ", "), runs$author, runs$licence,
          sub(" .*", "", licence_url[runs$licence]), runs$uuid), "",
  "## Left out (licence does not allow redistribution in the package, or not in the shipped set)", "",
  if (nrow(skipped)) sprintf("- %s: %s (%s, %s)", skipped$sp, skipped$image_title, skipped$contributor,
                             ifelse(nzchar(skipped$license), skipped$license, "unknown licence")) else "- none")
writeLines(md, file.path(out, "ATTRIBUTION.md"))
cat("tips", nrow(tip), "| segments", nrow(seg), "| icons", nrow(runs), "| skipped images", nrow(skipped),
    "| licences", paste(names(table(runs$licence)), table(runs$licence), collapse = ", "), "\n")
