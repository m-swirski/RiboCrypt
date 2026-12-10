rc_header_image <- function() {
  tags$head(
    tags$link(rel = "icon",
              href = file.path("images", "favicon.png"),
              type = "image/x-icon"))
}

rc_theme <- function() {
  # App v2 phase 3: one palette with the Home atlas (teal accent), calmer secondary, slightly
  # denser type; system font stack (no font download).
  bslib::bs_theme(
    version = 5,
    primary = "#218477", secondary = "#5b7280",
    success = "#5cb85c", font_scale = 1.1, bootswatch = "zephyr",
    base_font = "Inter, system-ui, -apple-system, 'Segoe UI', Roboto, 'Helvetica Neue', Arial, sans-serif",
    "border-radius" = "0.6rem", "link-color" = "#1b6f64")
}

rc_title <- function(home_enabled = FALSE) {
  withTags(
    a(href = if (home_enabled) "#home" else NULL,
      img(src = file.path("images", "logo_traces_update.png"),
          alt = "RiboCrypt",
          height = 50)))
}

rc_header_styling <- function() {
  tags$style(HTML("
  /* Reduce height of navbar */
  .navbar {
    min-height: 50px !important;
    padding-top: 5px !important;
    padding-bottom: 5px !important;
  }
  /* app v2 phase 3: quiet white navbar, teal active tab */
  .navbar { background: #fff !important; border-bottom: 1px solid #e2ebe8; box-shadow: none !important; }
  .navbar .nav-link { color: #3c5157 !important; border-radius: 8px; transition: background .15s, color .15s; }
  .navbar .nav-link:hover { background: #f2f8f6; color: #1b6f64 !important; }
  .navbar .nav-link.active, .navbar .show > .nav-link { color: #1b6f64 !important; font-weight: 600;
    box-shadow: inset 0 -2px 0 #218477; }
  .navbar .dropdown-menu { border: 1px solid #e2ebe8; border-radius: 12px; box-shadow: 0 10px 30px rgba(30,71,67,.12);
    padding: 6px; }
  .navbar .dropdown-item { border-radius: 8px; }
  /* the navbar's menus open over row 2 (the sticky context bar, z-index 1010, would cover their first items) */
  .navbar { position: relative; z-index: 1030; }
  .navbar .dropdown-menu { z-index: 1031; }
  .navbar .dropdown-item.active, .navbar .dropdown-item:active { background: #e3f1ed; color: #1b6f64; }
  body { background: #fff; color: #253f47; }
  .btn { border-radius: 10px; }
  /* Secondary actions (jumps, downloads, table buttons): outline, one look on every page. Shiny's plain actionButton
     (btn-default) and the DataTables buttons were filled slate with dark text; primary / outline / coloured buttons keep
     their own classes. Red is for destructive actions only (naming contract 2.4). */
  .btn-default:not(.btn-primary):not(.btn-secondary):not(.btn-success):not(.btn-danger):not(.btn-warning):not(.btn-info):not(.btn-light):not(.btn-dark):not(.btn-link):not([class*='btn-outline-']),
  .dt-buttons .btn.btn-secondary {
    background: #fff; color: var(--rc-ink, #253f47); border: 1px solid #c3d2ce; box-shadow: none; }
  .btn-default:not(.btn-primary):not(.btn-secondary):not(.btn-success):not(.btn-danger):not(.btn-warning):not(.btn-info):not(.btn-light):not(.btn-dark):not(.btn-link):not([class*='btn-outline-']):hover,
  .dt-buttons .btn.btn-secondary:hover {
    background: #f2f8f6; color: #1b6f64; border-color: var(--rc-accent, #218477); }
  .btn-default:not(.btn-primary):not([class*='btn-outline-']):disabled, .btn-default:not(.btn-primary):not([class*='btn-outline-']).disabled {
    opacity: .55; }
  .nav-tabs .nav-link.active { color: #1b6f64; border-bottom-color: #218477; }

  /* app v2: keep the search box on the menu row (right) */
  .navbar-nav .nav-link { white-space: nowrap; }
  .navbar .rc-app-search { margin-top: 2px; }
  /* row 2: context bar (rc_context_bar.R) */
  :root { --rc-ink: #253f47; --rc-muted: #74888a; --rc-accent: #218477; --rc-surface: #f6faf8;
          --rc-border: #e2ebe8; --rc-radius: 14px; }
  .rc-context-bar { position: sticky; top: 0; z-index: 1010; display: flex; align-items: center;
    justify-content: space-between; gap: 12px; flex-wrap: wrap; margin: 0 -12px 8px; padding: 6px 16px;
    min-height: 44px; background: rgba(255,255,255,.92); backdrop-filter: saturate(1.4) blur(8px);
    -webkit-backdrop-filter: saturate(1.4) blur(8px); border-bottom: 1px solid var(--rc-border);
    font-size: 14px; color: var(--rc-ink); }
  body[data-rc-tab='home'] .rc-context-bar, body[data-rc-tab='contact'] .rc-context-bar { display: none; }
  /* the sticky bar (desktop) never covers what is scrolled into view: --rc-ctx-h = bar height (rc_context_bar_js()) */
  @media (min-width: 769px) { html { scroll-padding-top: calc(var(--rc-ctx-h, 52px) + 8px); } }
  .rc-ctx-left, .rc-ctx-right { display: flex; align-items: center; gap: 8px; min-width: 0; }
  .rc-ctx-left { flex: 1 1 auto; overflow-x: auto; scrollbar-width: none; }
  .rc-ctx-left > .shiny-html-output { display: flex; align-items: center; gap: 8px; min-width: 0; }
  .rc-ctx-species em { font-weight: 600; font-size: 15px; white-space: nowrap; }
  .rc-ctx-empty { color: var(--rc-muted); font-style: italic; }
  .rc-ctx-sep { color: var(--rc-muted); }
  .rc-ctx-groups { display: inline-flex; gap: 6px; flex-wrap: nowrap; }
  .rc-ctx-chip { display: inline-flex; align-items: center; gap: 6px; white-space: nowrap; padding: 2px 10px;
    border-radius: 999px; background: var(--rc-surface); border: 1px solid var(--rc-border); font-size: 13px;
    cursor: default; }
  .rc-ctx-chip-n { font-variant-numeric: tabular-nums; color: var(--rc-accent); font-weight: 600; font-size: 12px; }
  .rc-ctx-more { color: var(--rc-muted); }
  .rc-ctx-desc { color: var(--rc-muted); font-size: 12px; white-space: nowrap; overflow: hidden;
    text-overflow: ellipsis; max-width: 32vw; }
  .rc-ctx-edit { font-size: 13px; white-space: nowrap; color: var(--rc-accent) !important; text-decoration: none; }
  .rc-ctx-edit:hover { text-decoration: underline; }
  .rc-ctx-gene { display: none; align-items: center; gap: 6px; padding: 2px 10px; border-radius: 999px;
    background: #eef7f5; color: var(--rc-accent); white-space: nowrap; font-size: 13px; }
  body.rc-tab-gene .rc-ctx-gene { display: inline-flex; }
  .rc-context-bar .rc-app-search { margin: 0 !important; width: 240px !important; }
  @media (max-width: 768px) {
    /* phones: folded menu (toggle) + compact bar, so a page starts within ~150 px of the top */
    .navbar { min-height: 0 !important; padding-top: 3px !important; padding-bottom: 3px !important; }
    .navbar .navbar-brand img { height: 40px; }
    .navbar .navbar-toggle, .navbar .navbar-toggler { padding: 4px 10px; }
    .navbar .navbar-collapse { max-height: calc(100vh - 60px); overflow-y: auto; }
    .navbar .navbar-collapse .navbar-nav > li > a { padding-top: 7px !important; padding-bottom: 7px !important; }
    .navbar .navbar-collapse .navbar-nav { margin: 4px 0 6px; gap: 0; }
    .rc-context-bar { position: static; padding: 4px 12px; gap: 4px 8px; min-height: 0; margin-bottom: 4px; }
    .rc-ctx-chip { padding: 1px 8px; }
    .rc-ctx-desc { display: none; }
    /* chips keep their width and the bar's left part scrolls sideways (they overlapped Edit / Report) */
    .rc-ctx-left > .shiny-html-output { flex: 0 0 auto; }
    .rc-ctx-right { flex: 1 1 100%; }
    .rc-context-bar .rc-app-search { width: 100% !important; }
  }
  /* page settings drawer (rc_page_settings) */
  .rc-page-settings { margin: 0 0 8px; }
  .rc-page-settings > summary { list-style: none; cursor: pointer; display: inline-flex; gap: 6px; align-items: center;
    font-size: 13px; color: var(--rc-muted); padding: 3px 10px; border: 1px solid var(--rc-border); border-radius: 999px; }
  .rc-page-settings > summary::-webkit-details-marker { display: none; }
  .rc-page-settings[open] > summary { color: var(--rc-accent); border-color: var(--rc-accent); }
  .rc-page-settings-body { margin-top: 8px; padding: 14px; border: 1px solid var(--rc-border);
    border-radius: var(--rc-radius); background: #fff; box-shadow: 0 6px 24px rgba(30,71,67,.07); }
  /* private pages while locked (rc_locked_page_ui) */
  .rc-locked-page { display: flex; justify-content: center; padding: 72px 16px; }
  .rc-locked-card { max-width: 460px; text-align: center; padding: 32px 28px; border: 1px solid #e2ebe8;
    border-radius: 16px; background: #fbfdfc; color: #4b6360; box-shadow: 0 6px 24px rgba(30,71,67,.06); }
  .rc-locked-card > .fa, .rc-locked-card > svg { font-size: 28px; color: #9aaba8; margin-bottom: 10px; }
  .rc-locked-card h3 { font-size: 22px; margin: 4px 0 8px; color: #253f47; }
  .rc-locked-card p { font-size: 15px; margin: 0; }
  /* design pass 2026-12-08: one top gap under the header. bslib adds a 20px navbar margin to every page and the
     hidden pre-rendered Gene pane (speed_gene_card.R, height 0) kept its 2 x 10px padding: ~70px of blank space. */
  .navbar + div > .tab-content > .tab-pane { margin-top: 6px !important; }
  .tab-content > .tab-pane.rc-prerender:not(.active) { padding: 0 !important; margin: 0 !important; }
  /* app v2: long DataTables page lists wrap instead of widening the page (phones) */
  .dataTables_wrapper .pagination { flex-wrap: wrap; }

  .navbar-brand {
    padding-top: 5px !important;
    padding-bottom: 5px !important;
    font-size: 18px;
  }

  .navbar-nav > li > a {
    padding-top: 10px !important;
    padding-bottom: 10px !important;
  }
"))
}

browser_ui_settings_style <- function() {
  tags$style(HTML("
      [id$='floating_settings'] {
        position: absolute;
        top: 80px;
        left: 20px;
        width: 350px;
        z-index: 1000;
        background-color: rgba(255, 255, 255, 0.95);
        border: 1px solid #ddd;
        padding: 15px;
        border-radius: 10px;
        box-shadow: 0 2px 10px rgba(0,0,0,0.2);
      }

      .floating_settings_panel.hidden {
        display: none !important;
      }

      .floating_settings_panel {
        max-width: 700px;
        max-height: 85vh;
        overflow-y: auto;
      }

      .tab-content > .tab-pane {
        padding: 10px !important;
      }

      .form-group {
        margin-bottom: 10px !important;
      }

      #clip {
        background-color: orange;
      }

      #settingsCollapse .panel-title {
        font-size: 0.75em;  /* Adjust this value to reduce the font size */
      }

    .selectize-input {
      font-size: 15px; /* Shrinks the font inside the selectize input box */
      height: 30px; /* Shrinks the height of the input box */
    }
    .selectize-dropdown {
      font-size: 15px; /* Shrinks the font inside the dropdown list */
    }
    .selectize-input .selectize-input-inner {
      padding: 2px; /* Adjust padding to fit the box */
    }
    .selectize-input .selectize-input-default {
      padding: 2px; /* Adjust padding inside input field */
    }
    .shiny-input-container:has(.selectize-control) > label {
      font-size: 17px;  /* Only affects labels for selectizeInput */
    }
    "))
}



