# App v2 phase 3: one layout for the Browser and MegaBrowser settings panels.
# The floating panel (id "floating_settings", toggled by the slider button) holds titled
# sections in a responsive grid instead of nested tabs. Input ids are unchanged (URLs,
# share links, caches and server code read them).

#' Titled settings section
#' @param title character
#' @param ... controls
#' @param icon_name Font Awesome icon name or NULL
#' @param hint optional one-line help under the title
#' @noRd
rc_settings_section <- function(title, ..., icon_name = NULL, hint = NULL) {
  tags$section(class = "rc-settings-section",
    tags$h6(class = "rc-settings-title", if (!is.null(icon_name)) shiny::icon(icon_name), title),
    if (!is.null(hint)) tags$div(class = "rc-settings-hint", hint),
    tags$div(class = "rc-settings-body", ...))
}

#' Two controls side by side (wrap on phones)
#' @noRd
rc_settings_pair <- function(...) tags$div(class = "rc-settings-pair", ...)

#' The floating settings panel (sections in a grid)
#' @param ns namespace
#' @param hidden start closed
#' @param ... rc_settings_section()s
#' @noRd
rc_settings_panel <- function(ns, ..., hidden = TRUE) {
  div(id = ns("floating_settings"),
      class = paste("floating_settings_panel rc-settings-panel", if (isTRUE(hidden)) "hidden"),
      tags$div(class = "rc-settings-head",
        tags$strong("Settings"),
        tags$button(type = "button", class = "btn-close", `aria-label` = "Close settings", title = "Close",
                    onclick = sprintf("document.getElementById('%s').click()", ns("toggle_settings")))),
      tags$div(class = "rc-settings-grid", ...))
}

#' Settings toggle button (slider icon)
#' @noRd
rc_settings_button <- function(ns) {
  actionButton(ns("toggle_settings"), NULL, icon = icon("sliders-h"), class = "rc-settings-toggle",
               title = "Settings", `aria-label` = "Settings")
}

#' CSS of the settings panel and the locus toolbar (shared by Browser and MegaBrowser)
#' @noRd
rc_settings_style <- function() {
  htmltools::singleton(tags$style(HTML("
  .rc-locus-toolbar { display: flex; align-items: flex-end; gap: 14px; flex-wrap: wrap; margin-bottom: 6px; }
  .rc-locus-toolbar > .rc-tool { flex: 0 0 auto; }
  .rc-locus-toolbar > .rc-tool-select { flex: 1 1 220px; max-width: 320px; min-width: 180px; }
  .rc-locus-toolbar .form-group, .rc-locus-toolbar .shiny-input-container { margin-bottom: 0 !important; }
  .rc-locus-toolbar .rc-tool-switches { display: flex; flex-direction: column; gap: 0; }
  .rc-locus-toolbar .rc-tool-switches .pretty { margin: 2px 0; }
  .rc-locus-toolbar .rc-tool-wide { flex: 0 1 240px; }
  .rc-locus-toolbar .rc-tool-end { margin-left: auto; }
  .rc-locus-toolbar .selectize-input { min-height: 38px; height: auto; }
  .rc-locus-toolbar .selectize-input .item { white-space: normal; overflow-wrap: anywhere; }
  .rc-settings-anchor { position: relative; }
  .rc-settings-toggle { width: 42px; height: 38px; border-radius: 10px; color: #fff !important; background: var(--rc-accent, #218477) !important;
    border: 0; box-shadow: 0 2px 8px rgba(33,132,119,.25); }
  .rc-settings-toggle:hover, .rc-settings-toggle:focus { background: #1b6f64 !important; color: #fff !important; }
  .rc-settings-panel { position: absolute !important; top: calc(100% + 8px) !important; left: 0 !important;
    z-index: 1020 !important; width: min(860px, calc(100vw - 32px)) !important; min-width: 0 !important; max-width: none !important;
    max-height: 78vh; overflow: auto; background: #fff !important; border: 1px solid var(--rc-border, #e2ebe8) !important;
    border-radius: 14px !important; box-shadow: 0 12px 40px rgba(30,71,67,.16) !important; padding: 0 !important; }
  .rc-settings-head { position: sticky; top: 0; z-index: 2; display: flex; justify-content: space-between; align-items: center;
    padding: 10px 16px; background: rgba(255,255,255,.96); border-bottom: 1px solid var(--rc-border, #e2ebe8); }
  .rc-settings-grid { display: grid; grid-template-columns: repeat(auto-fill, minmax(250px, 1fr)); gap: 4px 20px; padding: 8px 16px 14px; }
  .rc-settings-section { padding: 8px 0; border-bottom: 1px dashed #edf2f0; min-width: 0; }
  .rc-settings-title { font-size: 12px; text-transform: uppercase; letter-spacing: .08em; color: var(--rc-accent, #218477);
    margin: 4px 0 8px; font-weight: 700; }
  .rc-settings-title .fa, .rc-settings-title svg { margin-right: 6px; }
  .rc-settings-hint { font-size: 12px; color: #74888a; margin: -4px 0 6px; }
  .rc-settings-body { font-size: 14px; }
  .rc-settings-body .form-group, .rc-settings-body .shiny-input-container { margin-bottom: 8px !important; width: 100% !important; }
  .rc-settings-body .checkbox { margin: 2px 0; }
  .rc-settings-body label { font-size: 14px !important; }
  .rc-settings-body small, .rc-settings-body .help-block { font-size: 12px; color: #74888a; }
  .rc-settings-pair { display: grid; grid-template-columns: 1fr 1fr; gap: 8px; }
  .rc-settings-body .btn { font-size: 13px; }
  @media (max-width: 600px) { .rc-settings-pair { grid-template-columns: 1fr; } .rc-settings-panel { left: -8px !important; } }
  ")))
}

#' Script + style of the "Advanced" drawers (inst/js/rc_advanced.js / .css)
#' @noRd
rc_advanced_dependency <- function() {
  htmltools::htmlDependency("rc-advanced", as.character(utils::packageVersion("RiboCrypt")),
    src = c(file = system.file("js", package = "RiboCrypt")), script = "rc_advanced.js",
    stylesheet = "rc_advanced.css", all_files = FALSE)
}

#' Progressive disclosure: power-user controls in a closed "Advanced" drawer (design 2026-12-04)
#'
#' The controls stay in the page (hidden, not removed), so their input ids, defaults, URLs,
#' share links, bookmarks and server code are unchanged. The drawer opens by itself when one of
#' `defaults` holds a non-default value (restored link / bookmark / recipe), see rc_advanced.js.
#' @param ... controls
#' @param defaults named list, namespaced input id -> default value
#' @param label summary text
#' @param hint optional one-line help inside the drawer
#' @param open start open
#' @param class extra CSS class
#' @noRd
rc_advanced_drawer <- function(..., defaults = list(), label = "Advanced", hint = NULL, open = FALSE, class = NULL) {
  tags$details(class = paste(c("rc-advanced", class), collapse = " "), open = if (isTRUE(open)) NA else NULL,
    `data-rc-defaults` = as.character(jsonlite::toJSON(lapply(defaults, as.character), auto_unbox = TRUE)),
    rc_advanced_dependency(),
    tags$summary(label),
    tags$div(class = "rc-advanced-body", ..., if (!is.null(hint)) tags$div(class = "rc-advanced-hint", hint)))
}
