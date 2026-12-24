# Onboarding (app v2 phase 3, workflow T8): first-visit strip under the context bar and "?" help
# popovers that do not leave the page. Client: inst/js/rc_onboarding.js.
# Off switches: options(RiboCrypt.onboarding = FALSE) (no strip), options(RiboCrypt.help_popover = FALSE)
# ("?" jumps to the tutorial as before).

#' Link of "Show me an example" (recipe 1 of the tutorial: ATF4 heatmap, human libraries)
#' @keywords internal
rc_onboarding_example <- function() {
  "?level=single_locus&mode=heatmap&locus=ENST00000337304&collection=all_samples-Homo_sapiens"
}

#' First-visit strip (hidden until inst/js/rc_onboarding.js decides to show it)
#' @return tag
#' @keywords internal
rc_onboarding_strip <- function() {
  step <- function(n, ...) tags$span(class = "rc-onb-step", tags$b(n), " ", ...)
  tags$div(id = "rc-onboarding", class = "rc-onboarding", role = "note", hidden = NA,
    tags$span(class = "rc-onb-text", tags$strong("New here?"), " ",
      step(1, "Pick a species (Home)"), " · ", step(2, "Pick libraries (Select, optional)"), " · ",
      step(3, "Search a gene"), " · ", step(4, "Switch views in the menu.")),
    tags$span(class = "rc-onb-actions",
      tags$a(id = "rc-onboarding-example", class = "btn btn-outline-primary btn-sm", href = rc_onboarding_example(),
             "Show me an example"),
      tags$button(id = "rc-onboarding-dismiss", type = "button", class = "btn btn-primary btn-sm", "Got it")))
}

#' CSS of the strip, the help popover and the "?" button (A's tokens)
#' @keywords internal
rc_onboarding_css <- function() {
  ".rc-onboarding { display:flex; flex-wrap:wrap; gap:8px 16px; align-items:center; justify-content:space-between;
     padding:8px 16px; background:var(--rc-surface,#f6faf8); border-bottom:1px solid var(--rc-border,#e2ebe8);
     color:var(--rc-ink,#253f47); font-size:.92rem; }
   .rc-onboarding[hidden], body[data-rc-tab='contact'] .rc-onboarding { display:none; }
   .rc-onb-step b { display:inline-block; min-width:1.4em; height:1.4em; line-height:1.4em; text-align:center; border-radius:50%;
     background:var(--rc-accent,#218477); color:#fff; font-size:.8em; }
   .rc-onb-actions { display:flex; gap:8px; white-space:nowrap; }
   .rc-help-pop { position:fixed; z-index:2000; background:#fff; color:var(--rc-ink,#253f47); padding:14px 16px 12px 16px;
     border:1px solid var(--rc-border,#e2ebe8); border-radius:var(--rc-radius,14px); box-shadow:0 10px 32px rgba(30,71,67,.18);
     font-size:.92rem; line-height:1.45; }
   .rc-help-title { font-weight:700; margin:0 24px 4px 0; }
   .rc-help-text { margin:0 0 8px 0; }
   .rc-help-more { color:var(--rc-accent,#218477); font-weight:600; }
   .rc-help-close { position:absolute; top:6px; right:10px; border:0; background:none; font-size:1.3rem; line-height:1;
     color:var(--rc-muted,#74888a); min-width:32px; min-height:32px; }
   .rc-help-btn { border-radius:50%; width:32px; height:32px; padding:0; font-weight:700; margin-left:8px; }
   @media (max-width: 767px) { .rc-onboarding { padding:8px 12px; } .rc-help-btn { width:40px; height:40px; } }"
}

#' "?" button of a page: opens the popover of a tutorial section (tutorial_help_anchors() key)
#' @param section character(1), key of tutorial_help_anchors() (select, single-locus, meta-loci, global, translons, qc, data, share)
#' @param title tooltip
#' @return tag
#' @keywords internal
rc_help_button <- function(section, title = "What is this page? (short help; the page stays open)") {
  stopifnot(section %in% names(tutorial_help_anchors()))
  tags$button(type = "button", class = "btn btn-outline-secondary btn-sm rc-help-btn", title = title,
              `aria-label` = "Help", onclick = sprintf("fakeClick('tutorial', '%s')", section), "?")
}

#' Tutorial section of each page that has a share row (rc_with_share_link ids)
#' @keywords internal
rc_help_sections <- function() {
  c(share_single_locus = "single-locus", share_tracks = "single-locus", share_meta_loci = "meta-loci",
    share_global = "global", share_translons = "translons", share_qc = "qc")
}

#' Client script of the onboarding strip (inst/js/rc_onboarding.js)
#'
#' Kept out of rc_onboarding_server(): under devtools::load_all() the system.file() shim made the JIT
#' compile of rc_onboarding_server (second call, second session) stall for about 0.9 s (found by lt-a14).
#' @keywords internal
rc_onboarding_js <- function() {
  paste(readLines(system.file("js", "rc_onboarding.js", package = "RiboCrypt"), warn = FALSE, encoding = "UTF-8"), collapse = "\n")
}

#' Onboarding server: inserts the strip and the client script; "Read more in the tutorial" opens the
#' tutorial section and leaves a back-link to the page the user was on
#' @param input,output,session root session
#' @param state rc_app_v2_state()
#' @keywords internal
rc_onboarding_server <- function(input, output, session, state) {
  js <- rc_onboarding_js()
  strip <- if (isTRUE(getOption("RiboCrypt.onboarding", TRUE))) rc_onboarding_strip()
  shiny::insertUI("#rc-context-bar", "afterEnd", immediate = TRUE, session = session,
                  ui = tags$div(id = "rc-onboarding-holder", tags$style(HTML(rc_onboarding_css())), strip, tags$script(HTML(js))))
  shiny::observeEvent(input$rc_help_more, {
    section <- input$rc_help_more$section
    shiny::req(is.character(section), length(section) == 1L, section %in% tutorial_v2_sections()$id)
    current <- input$navbarID
    if (!identical(current, "tutorial")) {
      inputs <- stats::setNames(lapply(rc_back_link_inputs(), function(i) input[[i]]), rc_back_link_inputs())
      state$origin(list(tab = current, label = rc_back_link_label(current, inputs, shiny::isolate(state$views$translons)$translon)))
      session$userData$rc_request_tab <- "tutorial"
      rc_switch_tab(session, "tutorial")
    }
    session$sendCustomMessage("rc-scroll-to", list(id = section, delay = 500))
  })
  invisible(NULL)
}
