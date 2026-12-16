# Start RiboCrypt from a source checkout for the browser (end-to-end) tests: test_e2e_megabrowser_6c.R.
# Environment: RC_E2E_PKG (package source, default: the checkout this file is in), RC_E2E_PORT (required),
# RC_E2E_ORGANISMS (comma list of collection species, default "Homo_sapiens,Saccharomyces_cerevisiae"), RC_E2E_MERGED
# (comma list of extra species with merged tracks only, default none).
# Read-only on all data: same experiments and products as ~/livemount/run_RiboCrypt_app.R, restricted to the
# listed species so start-up stays short. Prints "RC_E2E_READY <pid>" once the app object is built.
t0 <- Sys.time()
pkg <- Sys.getenv("RC_E2E_PKG", normalizePath(file.path(dirname(sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))), "..", "..", "..")))
port <- as.integer(Sys.getenv("RC_E2E_PORT"))
stopifnot(!is.na(port))
species <- strsplit(Sys.getenv("RC_E2E_ORGANISMS", "Homo_sapiens,Saccharomyces_cerevisiae"), ",")[[1]]
suppressPackageStartupMessages({library(data.table); devtools::load_all(pkg, quiet = TRUE)})

all_exp <- list.experiments(validate = FALSE)
all_exp_meta <- all_exp[name %in% paste0("all_samples-", species), ]
# RC_E2E_MERGED: extra species with merged tracks only (no collection), e.g. the Ortholog comparators
merged <- setdiff(strsplit(Sys.getenv("RC_E2E_MERGED", ""), ",")[[1]], "")
all_exp <- rbindlist(list(all_exp[name %in% paste0("all_merged-", c(species, merged)), ], all_exp_meta))
metadata <- fread("~/livemount/Bio_data/NGS_pipeline/metadata_done_samples_extended.csv")
existing <- function(p) { p <- path.expand(p); if (file.exists(p)) p else NULL }
options(RiboCrypt.library_qc = existing("~/livemount/Bio_data/NGS_pipeline/metadata_done_samples_extended_qc.csv"),
        RiboCrypt.app_cache_mb = 512,
        RiboCrypt.prerender = c(ortholog = FALSE))
browser_options <- c(default_experiment = paste0("all_merged-", species[1]),
                     default_experiment_meta = paste0("all_samples-", species[1]),
                     default_gene = "ATF4-ENSG00000128272",
                     default_gene_meta = "ATF4-ENSG00000128272",
                     plot_on_start = "FALSE")
app <- RiboCrypt_app(validate.experiments = FALSE, all_exp = all_exp, all_exp_meta = all_exp_meta,
                     metadata = metadata, browser_options = browser_options,
                     home_html = system.file("home", "home.html", package = "RiboCrypt"),
                     options = list(launch.browser = FALSE, port = port, host = "127.0.0.1"))
cat(sprintf("RC_E2E_READY %d %.1f s\n", Sys.getpid(), as.numeric(difftime(Sys.time(), t0, units = "secs"))))
shiny::runApp(app, port = port, host = "127.0.0.1", launch.browser = FALSE)
