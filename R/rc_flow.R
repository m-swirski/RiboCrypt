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
  // Shiny 1.14 client: every setInputValue of a tick queues its own send, so N inputs set together give one message
  // with data and N - 1 messages with an empty data object (bursts of 20 on the Heatmap page). An empty update changes
  // nothing on the server except an empty flush cycle: it is not sent. (This script is inserted after the session
  // connected, so the patch is applied at once; shiny:connected covers a reconnect.)
  function noEmptyUpdates(){ var app = window.Shiny && Shiny.shinyapp;
    if (!app || app.rcNoEmptyUpdates || typeof app.sendInput !== 'function') return; app.rcNoEmptyUpdates = true;
    var send = app.sendInput; app.sendInput = function(values){ if (values && Object.keys(values).length === 0) return; return send.apply(this, arguments); }; }
  noEmptyUpdates(); if (window.jQuery) jQuery(document).on('shiny:connected', noEmptyUpdates);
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
    if (btn && v && idle && last === v && (!m.value || v === m.value)) {
      if (m.cancel_on_user_click) { var t = (window.rcUserClickAt || {})[m.button]; if (t && performance.now() - t < 1500) { clickDone(); return; } }
      (window.rcAutoClickAt = window.rcAutoClickAt || {})[m.button] = {t: performance.now(), output: m.output || null};
      btn.click(); clickDone(); return; }
    if (n < 480) setTimeout(function(){ clickWhenReady(m, n + 1, (v && idle) ? v : null); }, 100);
    else clickDone();
  }
  // Trusted clicks on buttons: remembered per button (a press the user made just before an automatic press
  // arrived cancels it), and after an automatic press a user press of the same button is dropped while that draw
  // is still on its way (until its output m.output renders, at most 8 s; 0.5 s without m.output), unless an input
  // of the page changed meanwhile: the user and the auto-draw pressing 'Update plot' together would draw twice.
  if (!window.rcClickGuard) { window.rcClickGuard = true;
    document.addEventListener('click', function(e){
      if (!e.isTrusted || !e.target || !e.target.closest) return;
      var b = e.target.closest('button[id]'); if (!b) return;
      var a = (window.rcAutoClickAt || {})[b.id];
      if (a && performance.now() - a.t < (a.output ? 8000 : 500)) { e.stopImmediatePropagation(); e.preventDefault(); return; }
      (window.rcUserClickAt = window.rcUserClickAt || {})[b.id] = performance.now();
    }, true);
    if (window.jQuery) {
      var release = function(match){ var g = window.rcAutoClickAt || {}; for (var k in g) if (match(k, g[k])) delete g[k]; };
      jQuery(document).on('shiny:value', function(e){ release(function(k, a){ return a.output && a.output === e.name; }); });
      jQuery(document).on('shiny:inputchanged', function(e){
        var n = e.name || ''; if (/^\\.clientdata|plotly_|_rc_|-go$/.test(n)) return;
        release(function(k){ var pre = k.replace(/[^-]*$/, ''); return pre && n.indexOf(pre) === 0; }); });
    } }
  function reg(){ if (window.rcFlowHandlers || !window.Shiny || !Shiny.addCustomMessageHandler) return;
    window.rcFlowHandlers = true;
    Shiny.addCustomMessageHandler('rc-click-when-ready', function(m){
      if (m.cancel_on_user_click) { var b = document.getElementById(m.button);
        if (b) b.addEventListener('click', function(e){ if (e.isTrusted) m.cancelled = true; }, {once: true}); }
      window.rcPendingClicks = (window.rcPendingClicks || 0) + 1; clickWhenReady(m, 0, null); }); }
  reg(); if (window.jQuery) jQuery(document).on('shiny:connected shiny:sessioninitialized', reg);
  }"
}
