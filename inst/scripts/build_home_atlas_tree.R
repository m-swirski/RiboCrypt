# Build the Home page atlas tree (interactive version of the RiboCrypt paper Fig. 1A).
#
# Usage:
#   Rscript build_home_atlas_tree.R <fig1_tree_dir> [<out_dir = inst/home>] [<licences = "CC0,PDM,CC BY">]
# <fig1_tree_dir> is the paper's fig1_tree folder holding data/species_tree_segments.tsv,
# data/species_tree_tips.tsv, data/catalogue_species.tsv, data/phylopic.tsv, the PhyloPic rasters it lists and
# cache/taxonomy.tsv (families; optional). Paper folder: ribocrypt_paper/data/refresh/fig1_tree (2026-12-10 build).
#
# Output (in <out_dir>):
#   atlas_tree.json   topology as cladogram segments (depth, tip position), tips with clade, silhouette runs with their
#                     precomputed layout (icon position and size, leader line, arc of shared icons), radii, viewBox.
#                     Library / study counts are NOT stored: the app joins them from the session's metadata.
#   silhouettes/*.png PhyloPic silhouettes, trimmed and downscaled (alpha only, tinted in the browser)
#   ATTRIBUTION.md    name, author, licence and source URL per shipped image, and the images left out
# Only images whose licence is in <licences> are shipped (default: CC0, public domain mark, CC BY and CC BY-SA with
# credit and licence link; Håkon 2026-12-10). NC, ND and unknown licences are never shipped by default.
# Files next to this script:
#   home_icon_overrides.tsv  rows as data/phylopic.tsv that replace the paper's image of a species (rat: the paper's
#                            image is CC BY-NC-SA); `file` is relative to this script's folder (home_icons/)
#   home_icon_licences.tsv   uuid, licence_url, attribution, contributor from the PhyloPic API (exact licence version
#                            and the credited author; the paper table has only the licence family and the uploader)
suppressPackageStartupMessages({ library(data.table); library(jsonlite); library(png) })

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) stop("Usage: Rscript build_home_atlas_tree.R <fig1_tree_dir> [out_dir] [licences]")
src <- normalizePath(args[1], mustWork = TRUE)
out <- if (length(args) >= 2) args[2] else "inst/home"
allowed <- if (length(args) >= 3) trimws(strsplit(args[3], ",")[[1]]) else c("CC0", "PDM", "CC BY", "CC BY-SA")
here <- local({ a <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)); if (length(a)) dirname(normalizePath(a[1])) else "inst/scripts" })
icon_px <- 72L   # longest side of a shipped silhouette (pixels)
# Emphasis of the most-studied species (Håkon 2026-12-11): name and silhouette of species with > BIG_LIBS libraries
# (catalogue_species.tsv of the paper's data/refresh/fig1_tree, the count the figure shows; E. coli is near the
# threshold, so build from that folder) BIG_SCALE times larger, TOP_SPECIES TOP_SCALE times. Same
# environment variables and defaults as the paper figure (ribocrypt_paper scripts/fig1_tree/07f_species_tree_fig.R):
# change both together so the Home wheel and Fig. 1A stay identical. Stored in atlas_tree.json ("emphasis", tip "scale").
emphasis <- list(min_libs = as.numeric(Sys.getenv("BIG_LIBS", "1000")), scale = as.numeric(Sys.getenv("BIG_SCALE", "1.15")),
                 top_species = Sys.getenv("TOP_SPECIES", "Homo sapiens"), top_scale = as.numeric(Sys.getenv("TOP_SCALE", "1.25")))
emphasis_scale <- function(sp, libs) ifelse(sp == emphasis$top_species, emphasis$top_scale, ifelse(!is.na(libs) & libs > emphasis$min_libs, emphasis$scale, 1))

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
licence_url_default <- c("CC0" = "https://creativecommons.org/publicdomain/zero/1.0/",
                 "PDM" = "https://creativecommons.org/publicdomain/mark/1.0/",
                 "CC BY" = "https://creativecommons.org/licenses/by/4.0/ (version as stated on the PhyloPic page)",
                 "CC BY-SA" = "https://creativecommons.org/licenses/by-sa/4.0/ (version as stated on the PhyloPic page)")

d <- file.path(src, "data")
seg <- fread(file.path(d, "species_tree_segments.tsv"))
tip <- fread(file.path(d, "species_tree_tips.tsv"))[order(y)]
cat_sp <- fread(file.path(d, "catalogue_species.tsv"))
pp <- fread(file.path(d, "phylopic.tsv"), sep = "\t")
pp[, file := ifelse(nzchar(file), file.path(src, file), file)]
ov_f <- file.path(here, "home_icon_overrides.tsv")
if (file.exists(ov_f)) { ov <- fread(ov_f, sep = "\t"); ov[, file := file.path(here, file)]
  pp <- rbind(pp[!species %in% ov$species], ov[, names(pp), with = FALSE]); cat("icon overrides:", paste(ov$species, collapse = ", "), "\n") }
lic_f <- file.path(here, "home_icon_licences.tsv")
lic <- if (file.exists(lic_f)) fread(lic_f, sep = "\t") else data.table(uuid = character(), licence_url = character(), attribution = character())
# credited author = the image's attribution on PhyloPic, else its contributor (uploader)
pp[, `:=`(licence_url = lic$licence_url[match(uuid, lic$uuid)], credit = lic$attribution[match(uuid, lic$uuid)])]
pp[is.na(credit) | !nzchar(credit), credit := contributor]
tip[, sp := rename_sp(sp)]; cat_sp[, sp := rename_sp(sp)]; pp[, species := rename_sp(species)]
stopifnot(all(tip$sp %in% cat_sp$sp), all(seg$group %in% names(pal)))
tip[, group := cat_sp$group[match(sp, cat_sp$sp)]]
tip[, emph := emphasis_scale(sp, cat_sp$libs[match(sp, cat_sp$sp)])]
cat("emphasis:", tip[emph != 1, paste0(sp, " x", emph, collapse = ", ")], "\n")

# Silhouette runs, as in the paper figure (scripts/fig1_tree/07f_species_tree_fig.R): a species with its own
# species-level image keeps its own icon; neighbouring tips of one family without one share an icon (or neighbours that
# show the same image). The run shows the image of its species with most libraries (own images first).
ic <- merge(tip[, .(sp, y)], pp[nzchar(uuid), .(sp = species, uuid, image_title, license, contributor = credit, file,
                                               licence_url, own = level == "species")], by = "sp")[order(y)]
ic[, ok := license %in% allowed]
skipped <- ic[ok == FALSE]
ic <- ic[ok == TRUE]
ic[, `:=`(libs = cat_sp$libs[match(sp, cat_sp$sp)], genus = sub(" .*", "", sp), emph = tip$emph[match(sp, tip$sp)])]
tax_f <- file.path(src, "cache", "taxonomy.tsv")   # NCBI taxonomy cache of the paper folder (family per species / genus)
ic[, family := genus]
if (file.exists(tax_f)) {
  tx <- fread(tax_f, sep = "\t", quote = "", na.strings = "", select = c("species", "genus", "family"))
  fam_sp <- unique(tx[!is.na(species) & !is.na(family), .(species, family)], by = "species")
  fam_ge <- unique(tx[!is.na(genus) & !is.na(family), .(genus, family)], by = "genus")
  ic[, family := fam_sp$family[match(sp, fam_sp$species)]][is.na(family), family := fam_ge$family[match(genus, fam_ge$genus)]]
  ic[is.na(family), family := genus]
} else message("no cache/taxonomy.tsv: silhouette runs by genus instead of family")
run <- integer(nrow(ic)); run[1] <- 1L; anchor <- if (ic$own[1]) ic$uuid[1] else NA
for (k in seq_len(nrow(ic))[-1]) {
  same_img <- ic$uuid[k] == ic$uuid[k - 1]; same_fam <- ic$family[k] == ic$family[k - 1]; adj <- ic$y[k] - ic$y[k - 1] <= 1.5
  clash <- ic$own[k] && !is.na(anchor) && anchor != ic$uuid[k]
  if (adj && (same_img || (same_fam && !clash))) run[k] <- run[k - 1] else { run[k] <- run[k - 1] + 1L; anchor <- NA }
  if (ic$own[k] && is.na(anchor)) anchor <- ic$uuid[k]
}
ic[, run := run]
runs <- ic[order(-own, -libs), .(ym = mean(range(y)), ymin = min(y), ymax = max(y), n = .N, species = list(sp[order(y)]),
                                 uuid = uuid[1], title = image_title[1], licence = license[1], author = contributor[1],
                                 licence_url = licence_url[1], file = file[1], emph = max(emph)), by = run][order(ymin)]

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
  c(w = w, h = h, fill = mean((if (length(dim(im)) == 2) 1 - im else im[, , dim(im)[3]]) > 0.5))   # fill: of the untrimmed image, as the paper
}
dir.create(file.path(out, "silhouettes"), showWarnings = FALSE, recursive = TRUE)
old <- list.files(file.path(out, "silhouettes"), pattern = "\\.png$", full.names = TRUE)
dims <- t(vapply(seq_len(nrow(runs)), function(i)
  shrink_icon(runs$file[i], file.path(out, "silhouettes", paste0(runs$uuid[i], ".png"))), numeric(3)))
stale <- setdiff(basename(old), paste0(runs$uuid, ".png"))
if (length(stale)) file.remove(file.path(out, "silhouettes", stale))
runs[, `:=`(w = dims[, "w"], h = dims[, "h"], fill = dims[, "fill"])]

# ---- Layout in viewBox units (centre 0,0), precomputed here so the browser only draws ----
# Port of the paper's figure layout (07f_species_tree_fig.R): names right after the bars; each run's icon beyond the
# names with a leader line from the name end (runs of several species: an arc along their names first); icons keep the
# circular order of their runs on two alternating tracks and are spread along the circle by a 1-D repel, so leaders do
# not cross; all icons shrink by a common factor when they do not fit. Differences from the paper: no panel edge (the
# viewBox grows with the layout), the outer track clears only its neighbours, and a final pass pushes touching icons out.
N <- nrow(tip); GAP <- 5L
G <- list(R0 = 150, R1 = 296, B0 = 306, BK = 22, LAB = 398, FS = 15)   # radii of tree, bars, names; name font size
P <- list(S0 = 40, SMAX = 76, arc = 11, name = 15, icon = 18, knee = 25, lead = 7, same = 12, other = 15)   # sizes, paddings
# name on the wheel: "G. species" (as short() in home.js), or the tip's label (paper: strain labels keep the genus)
tip_label <- c("Synechocystis pcc6803" = "Synechocystis")
short_name <- function(x) ifelse(x %in% names(tip_label), tip_label[x], ifelse(grepl("^\\S+ \\S", x), sub("^(\\S)\\S* ", "\\1. ", x), x))
pdf(NULL)   # Helvetica italic metrics (Arial has the same widths): width in points at FS pt = viewBox units at FS px
tip[, w := vapply(short_name(sp), function(l) grid::convertWidth(grid::grobWidth(grid::textGrob(l,
  gp = grid::gpar(fontsize = G$FS * emph, fontface = "italic"))), "bigpts", valueOnly = TRUE), numeric(1)), by = emph]
invisible(dev.off())
ang <- function(y) -pi / 2 + 2 * pi * (y + 0.5) / (N + GAP)             # as angle() in home.js
xy <- function(r, y) sprintf("%.1f,%.1f", r * cos(ang(y)), r * sin(ang(y)))
step <- function(R) 2 * pi * R / (N + GAP)                              # units per tip slot at radius R
lmax <- function(yc, win = 6) max(G$LAB + tip[abs(y - yc) <= win, w] + P$name)
M <- nrow(runs)
runs[, size := pmin(P$SMAX, P$S0 * (1 + 0.45 * log2(n))) * pmin(1, sqrt(0.3 / pmax(fill, 1e-3)))]
runs[, r_arc := G$LAB + vapply(species, function(s) max(tip[sp %in% s, w]), numeric(1)) + P$arc]
runs[, `:=`(track = rep_len(1:2, M), base = vapply(ym, lmax, numeric(1)))]
sp_u <- step(median(runs$base))
sep <- function(d, tr) vapply(seq_len(length(d) - 1), function(k)     # spacing needed between consecutive icons
  if (tr[k] == tr[k + 1]) (d[k] + d[k + 1]) / 2 + P$same else (if (tr[k] == 1) d[k] else d[k + 1]) / 2 + P$other, numeric(1))
f <- 1
for (it in 1:20) { if (sum(sep(runs$size * f, runs$track)) <= (N - 1) * sp_u * 0.97) break; f <- f * 0.95 }
runs[, size := size * f * emph]   # emphasis after the common shrink (the repel and the outer-track pass make room)
gapt <- sep(runs$size, runs$track) / sp_u; yi <- runs$ym
for (it in 1:2000) { moved <- FALSE                                     # 1-D repel, order preserving
  for (k in seq_len(M - 1)) { dd <- yi[k + 1] - yi[k]
    if (dd < gapt[k]) { sh <- (gapt[k] - dd) / 2; yi[k] <- yi[k] - sh; yi[k + 1] <- yi[k + 1] + sh; moved <- TRUE } }
  yi <- pmin(pmax(yi, -0.3), N - 0.7); yi <- yi + 0.02 * (runs$ym - yi)
  if (!moved) break }
runs[, yi := yi]
runs[, inner := pmax(base, vapply(yi, lmax, numeric(1), win = 3)) + P$icon]   # inner edge of the icon
runs[, ring := inner + size / 2]
for (k in which(runs$track == 2)) {                                     # outer track: clear the neighbours on the inner track
  nb <- intersect(c(k - 1, k + 1), seq_len(M))
  runs$ring[k] <- max(runs$inner[k], runs$ring[nb] + runs$size[nb] / 2 + 8) + runs$size[k] / 2 }
box <- function(k) { s <- runs$size[k] / max(runs$w[k], runs$h[k]); a <- ang(runs$yi[k])
  c(runs$ring[k] * cos(a), runs$ring[k] * sin(a), runs$w[k] * s / 2, runs$h[k] * s / 2) }
touch <- function(a, b, pad = 4) abs(a[1] - b[1]) < a[3] + b[3] + pad && abs(a[2] - b[2]) < a[4] + b[4] + pad
pushed <- 0L
for (k in seq_len(M)[-1]) for (it in 1:60) {                            # final pass: push an icon out while it touches another
  if (!any(vapply(seq_len(k - 1), function(j) touch(box(k), box(j)), logical(1)))) break
  runs$ring[k] <- runs$ring[k] + 5; pushed <- pushed + 1L }
runs[, r_end := ring - size / 2 - P$lead][, r_knee := pmax(r_arc, r_end - P$knee)]
runs[, leader := sprintf("M%sL%sL%s", xy(r_arc, ym), xy(r_knee, ym), xy(r_end, yi))]
runs[, arc := ifelse(n > 1, sprintf("M%sA%.1f,%.1f 0 0 1 %s", xy(r_arc, ymin - 0.3), r_arc, r_arc, xy(r_arc, ymax + 0.3)), NA_character_)]
view <- ceiling(max(runs$ring + runs$size / 2, G$LAB + tip$w) + 8)

# clades of new tree species for the app's species table (rc_home_catalog(): inst/home/species_clades.csv)
cl_f <- file.path(out, "species_clades.csv")
if (file.exists(cl_f)) { cl <- fread(cl_f); new <- tip[!sp %in% cl$species, .(species = sp, clade = group)]
  if (nrow(new)) { fwrite(rbind(cl, new), cl_f); cat("species_clades.csv: added", nrow(new), "species\n") } }

r4 <- function(x) round(x, 3)
# share-alike images need their exact licence; label with the version of the licence URL ("CC BY-SA 3.0")
stopifnot(all(!is.na(runs$licence_url[runs$licence %in% c("CC BY", "CC BY-SA")])), !any(grepl("-nc|-nd", runs$licence_url)))
ver <- sub("^.*/licenses/[a-z-]+/([0-9.]+)/.*$", "\\1", runs$licence_url)
runs[, licence_label := ifelse(!is.na(licence_url) & grepl("/licenses/", licence_url), paste(licence, ver), licence)]
runs[is.na(licence_url), licence_url := sub(" .*", "", licence_url_default[licence])]
groups <- names(pal)
json <- list(
  version = 2L,
  source = "RiboCrypt paper Fig. 1A: OTOL induced species tree (cladogram, no branch lengths), clade colours, PhyloPic silhouettes",
  n_tips = N, gap = GAP, max_depth = max(seg$xend), geom = G, view = view, emphasis = emphasis,
  groups = lapply(groups, function(g) list(name = g, colour = unname(pal[g]))),
  tips = lapply(seq_len(nrow(tip)), function(i) {
    x <- list(species = tip$sp[i], y = tip$y[i], group = tip$group[i])
    if (!is.na(tip_label[tip$sp[i]])) x$label <- unname(tip_label[tip$sp[i]])
    if (tip$emph[i] != 1) x$scale <- tip$emph[i]   # name font size factor (emphasis)
    if (!is.null(aliases[[tip$sp[i]]])) x$aliases <- I(aliases[[tip$sp[i]]])
    x }),
  # segments: x, y, xend, yend (x = depth from the root, y = tip position), group index (0-based in groups)
  segments = lapply(seq_len(nrow(seg)), function(i)
    c(seg$x[i], r4(seg$y[i]), seg$xend[i], r4(seg$yend[i]), match(seg$group[i], groups) - 1L)),
  # icons: one per run; a, r = angle and radius of the icon centre, size = longest side, leader = path from the name end
  # (or from the run's arc) to the icon, arc = bracket along the names of a run of several species
  icons = lapply(seq_len(M), function(i) {
    x <- list(file = paste0("silhouettes/", runs$uuid[i], ".png"), y = r4(runs$ym[i]), species = I(runs$species[[i]]),
         w = runs$w[i], h = runs$h[i], a = round(ang(runs$yi[i]), 4), r = round(runs$ring[i], 1), size = round(runs$size[i], 1),
         leader = runs$leader[i], title = runs$title[i], author = runs$author[i], licence = runs$licence[i],
         licence_label = runs$licence_label[i], licence_url = runs$licence_url[i], source = paste0("https://www.phylopic.org/images/", runs$uuid[i]))
    if (!is.na(runs$arc[i])) x$arc <- runs$arc[i]
    x })
)
writeLines(toJSON(json, auto_unbox = TRUE, digits = NA), file.path(out, "atlas_tree.json"))

md <- c("# Silhouettes on the Home page atlas tree", "",
  "Silhouettes from [PhyloPic](https://www.phylopic.org/). Changes made to every image: trimmed, downscaled to 72 px and",
  "tinted with the clade colour in the browser. Adapted CC BY-SA images are offered under the same CC BY-SA licence.",
  paste0("Generated by `inst/scripts/build_home_atlas_tree.R`; shipped licences: ", paste(allowed, collapse = ", "),
         ". Author = the image's attribution on PhyloPic (else its contributor); licence version from the PhyloPic API."), "",
  "| Image | Shown for | Author | Licence | Source |", "| --- | --- | --- | --- | --- |",
  sprintf("| %s | %s | %s | [%s](%s) | https://www.phylopic.org/images/%s |", runs$title,
          vapply(runs$species, paste, "", collapse = ", "), runs$author, runs$licence_label, runs$licence_url, runs$uuid), "",
  "## Left out (licence does not allow redistribution in the package, or not in the shipped set)", "",
  if (nrow(skipped)) sprintf("- %s: %s (%s, %s)", skipped$sp, skipped$image_title, skipped$contributor,
                             ifelse(nzchar(skipped$license), skipped$license, "unknown licence")) else "- none", "",
  "## Tree species without a silhouette", "",
  if (nrow(tip[!sp %in% ic$sp])) paste("-", tip[!sp %in% ic$sp, sp]) else "- none")
writeLines(md, file.path(out, "ATTRIBUTION.md"))
cat("tips", nrow(tip), "| segments", nrow(seg), "| icons", nrow(runs), "for", nrow(ic), "species | without icon", nrow(tip) - nrow(ic), "| shared", sum(runs$n > 1),
    "| shrink", round(f, 2), "| pushed", pushed, "| view", view, "| skipped images", nrow(skipped),
    "| licences", paste(names(table(runs$licence_label)), table(runs$licence_label), collapse = ", "), "\n")
