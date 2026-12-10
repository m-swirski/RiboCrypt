atlas_json <- function() jsonlite::fromJSON(system.file("home", "atlas_tree.json", package = "RiboCrypt"), simplifyVector = FALSE)

test_that("atlas tree JSON: 112 tips in tree order with clades, segments inside the tree", {
  x <- atlas_json()
  groups <- vapply(x$groups, `[[`, "", "name")
  expect_equal(x$n_tips, length(x$tips))
  expect_gte(x$n_tips, 100)
  y <- vapply(x$tips, `[[`, 0, "y")
  expect_equal(y, seq_along(y) - 1)
  sp <- vapply(x$tips, `[[`, "", "species")
  expect_false(anyDuplicated(sp) > 0)
  expect_true(all(vapply(x$tips, `[[`, "", "group") %in% groups))
  expect_true(all(grepl("^#[0-9a-f]{6}$", vapply(x$groups, `[[`, "", "colour"))))
  seg <- do.call(rbind, lapply(x$segments, unlist))
  expect_equal(ncol(seg), 5L)
  expect_true(all(seg[, c(1, 3)] >= 0 & seg[, c(1, 3)] <= x$max_depth))
  expect_true(all(seg[, c(2, 4)] >= 0 & seg[, c(2, 4)] <= x$n_tips - 1))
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
  expect_true(all(vapply(x$icons, `[[`, "", "licence") %in% c("CC0", "PDM", "CC BY")))
  credits <- readLines(file.path(home, "ATTRIBUTION.md"))
  for (f in files) expect_true(any(grepl(sub("\\.png$", "", basename(f)), credits, fixed = TRUE)))
  tips <- vapply(x$tips, `[[`, "", "species")
  expect_true(all(unlist(lapply(x$icons, `[[`, "species")) %in% tips))
  size <- sum(file.info(list.files(home, recursive = TRUE, full.names = TRUE))$size)
  expect_lt(size, 1.5e6)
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
