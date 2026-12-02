# fastp report of a library (QC -> Library card link). The FastQ report page was removed in app v2
# phase 2; the report is served per session through registerDataObj (never a static directory).

rc_fastq_report_response <- function(path, directory, context) {
  tryCatch({
    rc_access_check(context)
    root <- normalizePath(directory, mustWork = TRUE)
    file <- normalizePath(path, mustWork = TRUE)
    if (!startsWith(file, paste0(root, "/")) || dir.exists(file))
      stop("Report unavailable or access denied.", call. = FALSE)
    list(status = 200L, headers = list(
      "Content-Type" = "text/html; charset=UTF-8", "Cache-Control" = "no-store",
      "Content-Security-Policy" = "sandbox allow-scripts", "X-Content-Type-Options" = "nosniff"),
      body = readBin(file, "raw", n = file.info(file)$size))
  }, error = function(e) rc_access_response())
}

rc_fastq_report_url <- function(path, directory, session = shiny::getDefaultReactiveDomain()) {
  if (is.null(session)) stop("A report requires an active session.", call. = FALSE)
  context <- session$userData$ribocrypt_access
  # Register only this report; never expose its directory through a static resource.
  session$registerDataObj("fastq_report", NULL, function(data, req) {
    rc_fastq_report_response(path, directory, context)
  })
}

#' fastp report of a library, if the study kept one (shown as a link in the QC library card)
#' @param study_dir character, the library's aligned/ directory
#' @param run character
#' @return list(path, directory) or NULL
#' @keywords internal
qc_fastp_report_path <- function(study_dir, run) {
  if (!length(study_dir) || is.na(study_dir)) return(NULL)
  trim_dir <- file.path(dirname(study_dir), "trim")
  if (!dir.exists(trim_dir)) return(NULL)
  hits <- list.files(trim_dir, pattern = paste0("^(report_)?", run, "([._].*)?\\.html$"), full.names = TRUE)
  if (length(hits) < 1L) return(NULL)
  list(path = hits[1L], directory = trim_dir)
}
