# App v2 phase 3 workflow features (builder W): one wiring call for the app server.

#' Start the workflow helpers of a session: back-link row (rc_back_link.R), and the later ones
#' (onboarding strip, bad-link notice) as they are added. Called once from the RiboCrypt_app() server.
#' @param input,output,session root session
#' @param v2 rc_app_v2_state()
#' @param metadata sample metadata or NULL; all_exp experiment table; gene_index reactive gene list;
#'  browser_options named character (row actions, rc_open_in.R); home_enabled logical (bad links open Home)
#' @keywords internal
rc_flow_server <- function(input, output, session, v2, metadata = NULL, all_exp = NULL, gene_index = NULL,
                           browser_options = c(), home_enabled = TRUE) {
  shiny::insertUI("head", "beforeEnd", immediate = TRUE, session = session, ui = tags$script(HTML(rc_flow_js())))
  rc_back_link_server(input, output, session, v2)
  rc_row_actions_server(input, output, session, v2, metadata, all_exp, gene_index, browser_options)
  rc_bad_link_server(input, session, home = home_enabled)
  invisible(NULL)
}

#' Client fixes shared by the workflow features
#'
#' A navbar dropdown stays open when one of its tabs is selected by the server (jump buttons, share
#' links, Back): Bootstrap adds `show` to the menu of a programmatically shown dropdown tab. Close it
#' unless the user opened it.
#' @keywords internal
rc_flow_js <- function() {
  "if (!window.rcFlowBound) { window.rcFlowBound = true;
  document.addEventListener('shown.bs.tab', function(e){
    var a = e.target; if (!a || !a.closest || !a.closest('#navbarID')) return;
    setTimeout(function(){
      document.querySelectorAll('#navbarID .dropdown-menu.show').forEach(function(m){
        var t = m.parentElement && m.parentElement.querySelector('.dropdown-toggle');
        if (t && t.getAttribute('aria-expanded') === 'true') return;
        m.classList.remove('show'); });
    }, 0);
  }); }"
}
