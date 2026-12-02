test_that("the UMAP canvas renderer: payload decoding, colour buckets, lasso and labels", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  withr::local_envvar(RIBOCRYPT_UMAP_CANVAS_JS = system.file("js", "umap_canvas.js", package = "RiboCrypt"))
  result <- suppressWarnings(system2(node, c("--test", shQuote(test_path("js", "umap-canvas.cjs"))),
                                    stdout = TRUE, stderr = TRUE))
  expect_null(attr(result, "status"), info = paste(result, collapse = "\n"))
})

test_that("the renderer reads the payload the R builder writes", {
  node <- Sys.which("node")
  skip_if(!nzchar(node), "Node.js is required for JavaScript tests")
  dt <- data.table::data.table(`UMAP 1` = c(0, 1, 2, 3), `UMAP 2` = c(0, 2, 4, 6), sample = paste0("SRR", 1:4),
                               tissue = c("kidney", "kidney", "liver", NA), BioProject = c("P1", "P2", "P2", "P2"))
  meta <- data.frame(Run = dt$sample, spots = c(1e5, 1e6, 1e7, NA))
  file <- withr::local_tempfile(fileext = ".json")
  writeLines(rc_umap_payload_json(rc_umap_payload(dt, qc = meta)), file)
  js <- sprintf("const u=require(%s);const d=u.decodePayload(JSON.parse(require('fs').readFileSync(%s,'utf8')));
    const b=u.colourBuckets(d,'tissue',[]);console.log(JSON.stringify({n:d.n,x:Array.from(d.coords[0]).map(v=>Math.round(v*100)/100),
    ids:d.columns.map(c=>c.id),names:b.names,idx:d.runIndex.get('SRR3'),q:Array.from(d.columns[2].q)}));",
    jsonlite::toJSON(system.file("js", "umap_canvas.js", package = "RiboCrypt"), auto_unbox = TRUE), jsonlite::toJSON(file, auto_unbox = TRUE))
  script <- withr::local_tempfile(fileext = ".cjs"); writeLines(js, script)
  out <- jsonlite::fromJSON(system2(node, shQuote(script), stdout = TRUE))
  expect_identical(out$n, 4L); expect_equal(out$x, c(0, 1, 2, 3)); expect_identical(out$ids, c("tissue", "BioProject", "spots"))
  expect_identical(out$names, c("kidney", "liver", "not annotated")); expect_identical(out$idx, 2L)
  expect_identical(out$q[4], 255L); expect_lt(out$q[1], out$q[3])
})
