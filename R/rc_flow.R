# App v2 phase 3 workflow features (builder W): one wiring call for the app server.

#' Start the workflow helpers of a session: back-link row (rc_back_link.R), and the later ones
#' (onboarding strip, bad-link notice) as they are added. Called once from the RiboCrypt_app() server.
#' @param input,output,session root session
#' @param v2 rc_app_v2_state()
#' @param metadata sample metadata or NULL; all_exp experiment table; gene_index reactive gene list;
#'  browser_options named character (row actions, rc_open_in.R)
#' @keywords internal
rc_flow_server <- function(input, output, session, v2, metadata = NULL, all_exp = NULL, gene_index = NULL,
                           browser_options = c()) {
  rc_back_link_server(input, output, session, v2)
  rc_row_actions_server(input, output, session, v2, metadata, all_exp, gene_index, browser_options)
  invisible(NULL)
}
