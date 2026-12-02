# Data menu (app v2 phase 2, old "QC / metadata"): Samples and Studies. SRA search, the organism UMAP
# (duplicate of the Observatory), Frame bias and FastQ report were removed; old links redirect
# (rc_legacy_tab_redirects()).
metadata_ui <- function(id, all_exp, all_exp_meta, label = "metadata", extra_tabs = list(),
                        title = "Data") {
  do.call(navbarMenu, c(list(
    title = title, icon = icon("layer-group"),
    sample_info_ui("sample_info"),
    study_info_ui("study_info")), extra_tabs))
}

#' @param request reactive rc_view_request or NULL: level "data" with study / run filters the table
#' @noRd
metadata_server <- function(id, all_experiments, metadata, all_exp_meta,
                            browser_options, request = shiny::reactive(NULL), collections = all_exp_meta$name) {
  if (!is.null(metadata)) {
    sample_info_server("sample_info", metadata, browser_options["search_on_init"], request = request)
  } else print("No metadata given, ignoring Sample_info server.")
  # returns the study card's list(select_request, view_request) (rc_connect_feature())
  study_info_server("study_info", all_experiments, metadata, request = request, collections = collections)
}
