# Nightly QA fix (fix/qa-dots-20261226)

test_that("translon link labels are the ID in every filter set and export (QA 2026-12-26)", {
  dt <- data.table::data.table(ID = c("pep1", "pep70718", "pep3"), external_gene_name = c("BUD23", "ATF4", "ATF4"),
                               ensembl_gene_id = c("ENSG1", "ENSG2", "ENSG2"), ensembl_tx_name = c("ENST1", "ENST2", "ENST2"),
                               coordinates = c("chr7:1-30:+", "chr22:39520586-39520591:+", "chr22:39521000-39521300:+"))
  data.table::setattr(dt, "exp", "all_merged-Homo_sapiens")
  label <- function(link) sub("^.*>([^<]*)</a>$", "\\1", link)
  all_rows <- translon_table_with_links(dt, "https://ribocrypt.org")
  atf4 <- dt[external_gene_name == "ATF4"]; data.table::setattr(atf4, "exp", "all_merged-Homo_sapiens")
  filtered <- translon_table_with_links(atf4, "https://ribocrypt.org")
  expect_identical(label(all_rows$link), c("pep1", "pep70718", "pep3"))
  expect_identical(label(filtered$link), c("pep70718", "pep3"))
  expect_identical(label(all_rows$link[all_rows$ID == "pep70718"]), label(filtered$link[filtered$ID == "pep70718"]))
  expect_false(any(grepl("Translon_", c(all_rows$link, filtered$link), fixed = TRUE)))
  # no ID: a neutral label, never a row number; markup in an ID is escaped
  expect_identical(translon_link_labels(data.table::data.table(x = 1:2)), c("Open", "Open"))
  expect_identical(translon_link_labels(data.table::data.table(ID = c(NA, "", "a<b"))), c("Open", "Open", "a&lt;b"))
})
