atlas_json <- function() jsonlite::fromJSON(system.file("home", "atlas_tree.json", package = "RiboCrypt"), simplifyVector = FALSE)

test_that("atlas tree JSON: 125 tips in tree order with clades, segments inside the tree", {
  x <- atlas_json()
  groups <- vapply(x$groups, `[[`, "", "name")
  expect_equal(x$n_tips, length(x$tips))
  expect_gte(x$n_tips, 125)
  y <- vapply(x$tips, `[[`, 0, "y")
  # position on the circle in tip slots: emphasised species have wider slots (slot), span = total width
  slot <- vapply(x$tips, function(t) if (is.null(t$slot)) 1 else t$slot, 0)
  expect_equal(y, cumsum(slot) - slot / 2 - 0.5, tolerance = 1e-3)
  expect_equal(x$span, sum(slot), tolerance = 1e-6)
  sp <- vapply(x$tips, `[[`, "", "species")
  expect_false(anyDuplicated(sp) > 0)
  expect_true(all(vapply(x$tips, `[[`, "", "group") %in% groups))
  expect_true(all(grepl("^#[0-9a-f]{6}$", vapply(x$groups, `[[`, "", "colour"))))
  seg <- do.call(rbind, lapply(x$segments, unlist))
  expect_equal(ncol(seg), 5L)
  expect_true(all(seg[, c(1, 3)] >= 0 & seg[, c(1, 3)] <= x$max_depth))
  expect_true(all(seg[, c(2, 4)] >= min(y) - 1e-3 & seg[, c(2, 4)] <= max(y) + 1e-3))
  expect_true(all(seg[, 1] == seg[, 3] | seg[, 2] == seg[, 4]))   # radial or arc
  expect_true(all(seg[, 5] %in% (seq_along(groups) - 1)))
  # every tip is reached by a branch at full depth
  expect_true(all(y %in% seg[seg[, 3] == x$max_depth, 2]))
  # no counts baked in: they come from the session
  expect_false(any(c("libs", "libraries", "studies") %in% unlist(lapply(x$tips, names))))
  # every species of the tree has a clade in species_clades.csv
  cl <- utils::read.csv(system.file("home", "species_clades.csv", package = "RiboCrypt"), stringsAsFactors = FALSE)
  expect_true(all(sp %in% cl$species))
})

test_that("silhouettes are shipped, redistributable and credited; inst/home stays small", {
  x <- atlas_json()
  home <- system.file("home", package = "RiboCrypt")
  files <- unique(vapply(x$icons, `[[`, "", "file"))
  expect_true(all(file.exists(file.path(home, files))))
  lic <- vapply(x$icons, `[[`, "", "licence"); url <- vapply(x$icons, `[[`, "", "licence_url")
  expect_true(all(lic %in% c("CC0", "PDM", "CC BY", "CC BY-SA")))   # never NC / ND (rat: CC0 replacement of the paper's image)
  expect_false(any(grepl("nc|nd", paste(lic, url), ignore.case = TRUE)))
  expect_true(all(grepl("^https://creativecommons.org/licenses/by-sa/[0-9.]+/$", url[lic == "CC BY-SA"])))
  expect_true(all(grepl("^https://creativecommons.org/(licenses/by/[0-9.]+|publicdomain/(zero|mark)/1.0)/$", url[lic != "CC BY-SA"])))
  expect_true(all(grepl("^https://www.phylopic.org/images/[0-9a-f-]{36}$", vapply(x$icons, `[[`, "", "source"))))
  rat <- Filter(function(i) "Rattus norvegicus" %in% unlist(i$species), x$icons)
  expect_length(rat, 1L); expect_equal(rat[[1]]$licence, "CC0")
  expect_equal(Filter(function(t) t$species == "Synechocystis pcc6803", x$tips)[[1]]$label, "Synechocystis")
  credits <- readLines(file.path(home, "ATTRIBUTION.md"))
  for (f in files) expect_true(any(grepl(sub("\\.png$", "", basename(f)), credits, fixed = TRUE)))
  tips <- vapply(x$tips, `[[`, "", "species")
  expect_true(all(unlist(lapply(x$icons, `[[`, "species")) %in% tips))
  size <- sum(file.info(list.files(home, recursive = TRUE, full.names = TRUE))$size)
  expect_lt(size, 1.5e6)
})

test_that("paper Fig. 1A layout is precomputed: every icon has a leader line, shared icons an arc, all inside the view", {
  x <- atlas_json()
  expect_equal(x$version, 3L)
  expect_true(all(c("R0", "R1", "B0", "BK", "LAB", "FS") %in% names(x$geom)))
  ic <- x$icons
  n <- lengths(lapply(ic, `[[`, "species"))
  expect_true(all(vapply(ic, function(i) grepl("^M-?[0-9.]+,-?[0-9.]+L-?[0-9.]+,-?[0-9.]+L-?[0-9.]+,-?[0-9.]+$", i$leader), logical(1))))
  expect_equal(vapply(ic, function(i) !is.null(i$arc), logical(1)), n > 1)   # arc only where species share the icon
  expect_true(all(vapply(ic[n > 1], function(i) grepl("^M-?[0-9.]+,-?[0-9.]+A[0-9.]+,[0-9.]+ 0 0 1 -?[0-9.]+,-?[0-9.]+$", i$arc), logical(1))))
  expect_gte(sum(n > 1), 10)
  # each species is tied to exactly one icon; the species of an icon are neighbours on the tree
  sp <- unlist(lapply(ic, `[[`, "species"))
  expect_false(anyDuplicated(sp) > 0)
  y <- stats::setNames(vapply(x$tips, `[[`, 0, "y"), vapply(x$tips, `[[`, "", "species"))
  expect_true(all(vapply(ic, function(i) { v <- sort(y[unlist(i$species)]); all(diff(v) <= 1.5) }, logical(1))))
  # the Saccharomyces yeasts share one icon (many names -> one silhouette), human keeps its own
  yeast <- Filter(function(i) "Saccharomyces cerevisiae" %in% unlist(i$species), ic)[[1]]
  expect_gte(length(yeast$species), 5)
  expect_equal(unlist(Filter(function(i) "Homo sapiens" %in% unlist(i$species), ic)[[1]]$species), "Homo sapiens")
  # icons beyond the names and inside the viewBox, in circular order (leaders cannot cross)
  r <- vapply(ic, `[[`, 0, "r"); size <- vapply(ic, `[[`, 0, "size"); a <- vapply(ic, `[[`, 0, "a")
  expect_true(all(r - size / 2 > x$geom$LAB + 20 & r + size / 2 <= x$view))
  expect_false(is.unsorted(a))
  expect_lt(x$view, 720)   # a larger view shrinks the wheel on the page
})

test_that("most-studied species are emphasised (one source for the wheel and paper Fig. 1A: the json's emphasis block)", {
  x <- atlas_json()
  em <- x$emphasis
  expect_setequal(names(em), c("min_libs", "text_scale", "icon_scale", "slot", "top_species", "top_text_scale", "top_icon_scale", "top_slot", "icon_max"))
  expect_equal(em$min_libs, 1000); expect_equal(em$top_species, "Homo sapiens")
  # tasteful: the top species is the most prominent, nothing grows by more than half
  expect_true(em$top_text_scale > em$text_scale && em$text_scale > 1 && em$top_text_scale <= 1.5)
  expect_true(em$top_icon_scale > em$icon_scale && em$icon_scale > 1 && em$top_icon_scale <= 1.5)
  sp <- vapply(x$tips, `[[`, "", "species")
  sc <- stats::setNames(vapply(x$tips, function(t) if (is.null(t$scale)) 1 else t$scale, 0), sp)
  slot <- stats::setNames(vapply(x$tips, function(t) if (is.null(t$slot)) 1 else t$slot, 0), sp)
  expect_equal(sc[["Homo sapiens"]], em$top_text_scale); expect_equal(slot[["Homo sapiens"]], em$top_slot)
  expect_true(all(sc[c("Mus musculus", "Saccharomyces cerevisiae")] == em$text_scale))   # far above the threshold (E. coli is near it)
  expect_true(all(sc[sc != 1] %in% c(em$text_scale, em$top_text_scale)))
  expect_lte(sum(sc != 1), 10)   # only a handful of species pass 1000 libraries
  # a larger name gets a slot at least as much wider, so it cannot touch its neighbours
  expect_true(all(slot >= sc)); expect_equal(slot != 1, sc != 1)
  # icons are sized by ink (visual weight = size * sqrt(opaque area)), so the thin standing human reads at least as large
  # as its neighbours: taller than the chimpanzee icon, and the heaviest of the single-species mammal icons
  ic <- x$icons; of <- function(s) ic[[which(vapply(ic, function(i) s %in% unlist(i$species), logical(1)))]]
  height <- function(i) i$size * i$h / max(i$w, i$h)
  expect_gt(height(of("Homo sapiens")), 1.3 * height(of("Pan troglodytes")))
  expect_lte(of("Homo sapiens")$size, em$icon_max * 40 + 0.1)   # P$S0 = 40 in the build script
  expect_gt(of("Mus musculus")$size, of("Macaca mulatta")$size)
})

test_that("home.js geometry, join and full tree drawing work in node", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "node not available")
  script <- testthat::test_path("..", "..", "inst", "home", "home_js_check.cjs")
  if (!file.exists(script)) script <- system.file("home", "home_js_check.cjs", package = "RiboCrypt")
  skip_if(!file.exists(script), "home_js_check.cjs not found")
  out <- system2(node, c(shQuote(script), shQuote(system.file("home", package = "RiboCrypt"))), stdout = TRUE, stderr = TRUE)
  expect_equal(attr(out, "status") %||% 0L, 0L, info = paste(out, collapse = "\n"))
  expect_true(any(grepl("^OK", out)), info = paste(out, collapse = "\n"))
})

test_that("species renamed 2026-12-08: new names on the tree and in the clades, old names still resolve", {
  x <- atlas_json()
  tips <- vapply(x$tips, `[[`, "", "species")
  al <- stats::setNames(lapply(x$tips, function(t) unlist(t$aliases)), tips)
  renamed <- c("Cryptococcus neoformans var. grubii" = "Cryptococcus neoformans", "Zymomonas mobilis ZM4" = "Zymomonas mobilis",
               "Synechocystis" = "Synechocystis pcc6803", "Sars cov2" = "Betacoronavirus pandemicum",
               "Porcine epidemic diarrhea virus" = "Alphacoronavirus porci")
  expect_false(any(names(renamed) %in% tips))
  for (old in names(renamed)) if (renamed[[old]] %in% tips) expect_true(old %in% al[[renamed[[old]]]], info = old)
  expect_true(all(c("Zymomonas mobilis", "Synechocystis pcc6803") %in% tips))
  # JEC21 (cryptococcus_deneoformans) shares the Cryptococcus neoformans tip; the tip's own name stays first (H99 target)
  expect_true("Cryptococcus deneoformans" %in% al[["Cryptococcus neoformans"]])
  expect_false("Cryptococcus deneoformans" %in% tips)
  expect_true(all(unlist(lapply(x$icons, `[[`, "species")) %in% tips))
  cl <- utils::read.csv(system.file("home", "species_clades.csv", package = "RiboCrypt"), stringsAsFactors = FALSE)
  expect_false(anyDuplicated(cl$species) > 0)
  new <- c(unname(renamed), "Cryptococcus deneoformans")
  expect_true(all(c(new, names(renamed)) %in% cl$species))
  expect_equal(cl$clade[match(unname(renamed), cl$species)], cl$clade[match(names(renamed), cl$species)])
  expect_equal(translon_atlas_order("Synechocystis pcc6803", cl)$clade, "Bacteria")
})
