# Extracted from test_showcase.R:114

# prequel ----------------------------------------------------------------------
show_meta <- function() data.table::data.table(
  Run = sprintf("SRR%02d", 1:20), ScientificName = "Homo sapiens",
  BioProject = c(rep("PRJNA238879", 4), rep("PRJNA289569", 4), rep("PRJNA1483377", 4), rep("PX", 4), rep("PY", 4)),
  CONDITION = c("WT", "WT", "arsenite", "arsenite", "control", "control", "control_arsenite", "control_arsenite",
                "dmso", "dmso", "tm", "tm", rep("", 8)),
  INHIBITOR = c(rep("chx", 12), "harr", "harr", "chx", "chx", "frozen", "frozen", "frozen", "frozen"))

# test -------------------------------------------------------------------------
cards <- showcase_read()
alb <- as.list(cards[id == "alb_liver"])
r <- showcase_request(alb, show_meta())
expect_identical(r$level, "gene_card")
expect_identical(r$locus$id, "ALB")
expect_null(r$subset)
out <- showcase_cards(cards[id == "alb_liver"], show_meta(), "all_samples-Homo_sapiens")
expect_identical(out$url, "?level=gene_card&locus=ALB&collection=all_samples-Homo_sapiens")
expect_match(as.character(showcase_card_ui(as.list(out))), "Gene · all libraries", fixed = TRUE)
