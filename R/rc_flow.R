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
  rc_onboarding_server(input, output, session, v2)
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
  });
  // Click a button once a select has a value that stayed the same for two polls and Shiny is idle
  // (auto-draw on arrival: the gene / isoform selects are refilled while a page starts). Polls every 100 ms
  // (200 ms until 2026-12-09: up to 0.4 s of the first Tracks draw), for 48 s at most. window.rcPendingClicks
  // counts the waiting clicks: the first-render gate (first_render_gate.js) treats the landing tab as not drawn yet.
  function clickDone(){ window.rcPendingClicks = Math.max(0, (window.rcPendingClicks || 1) - 1); }
  function clickWhenReady(m, n, last){
    if (m.cancelled) { clickDone(); return; }  // the user pressed the button meanwhile (no double draw)
    var sel = document.getElementById(m.select), btn = document.getElementById(m.button);
    var v = sel ? (sel.selectize ? sel.selectize.getValue() : sel.value) : '';
    var idle = !document.documentElement.classList.contains('shiny-busy');
    if (btn && v && idle && last === v && (!m.value || v === m.value)) { btn.click(); clickDone(); return; }
    if (n < 480) setTimeout(function(){ clickWhenReady(m, n + 1, (v && idle) ? v : null); }, 100);
    else clickDone();
  }
  function reg(){ if (window.rcFlowHandlers || !window.Shiny || !Shiny.addCustomMessageHandler) return;
    window.rcFlowHandlers = true;
    Shiny.addCustomMessageHandler('rc-click-when-ready', function(m){
      if (m.cancel_on_user_click) { var b = document.getElementById(m.button);
        if (b) b.addEventListener('click', function(e){ if (e.isTrusted) m.cancelled = true; }, {once: true}); }
      window.rcPendingClicks = (window.rcPendingClicks || 0) + 1; clickWhenReady(m, 0, null); }); }
  reg(); if (window.jQuery) jQuery(document).on('shiny:connected shiny:sessioninitialized', reg);
  }"
}
