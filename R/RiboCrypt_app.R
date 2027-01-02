#' Create RiboCrypt app
#' @param validate.experiments logical, default TRUE, set to FALSE
#' to allow starting the app with malformed experiments, be careful
#' will crash if you try to load that experiment!
#' @param options list of arguments, default
#'  \code{list("launch.browser" = ifelse(interactive(), TRUE, FALSE))}
#' @param all_exp a data.table, default:
#' \code{list.experiments(validate = validate.experiments)}. Which experiments
#' do you want to allow your app to see, default is all in your system config
#' path.
#' @param browser_options named character vector of browser specific arguments:\cr
#' - default_experiment : Which experiment to select, default: first one\cr
#' - default_gene : Which genes to select, default: first one\cr
#' - default_isoform : Which isoform to select, default: first one\cr
#' - default_libs : Which libraries to select: first one, else a single string,
#' where libs are seperated by ",", like "RFP_WT_r1|RFP_WT_r2". Also support
#'  run ids (SRR... etc)\cr
#' - default_kmer : K-mer windowing size, default: 1\cr
#' - default_frame_type : Ribo-seq line type, default: "lines"\cr
#' - default_view_mode : "tx", alternative "genomic"
#' - default_experiment_meta : Which experiment to select for meta analysis,
#'    default: first one\cr
#' - default_gene_meta : Which genes to select for meta analysis,
#'   default: first one\cr
#' - default_isoform_meta : Which isoform to select for meta analysis,
#'    default: first one\cr
#' - translons : Use translon annotation, default "FALSE"\cr
#' - plot_on_start : Draw the Tracks plot at app start, before the page is visited, default: "FALSE".
#'   The Tracks page always draws on its first visit (and after Home "Open in Tracks"); a link with "go=FALSE" opts out\cr
#' - hide_settings : Hide settings bar in browser on start, default "TRUE"\cr
#' @param init_tab_focus character, default "browser". Which tab to open on
#' init. With a Home page (`home_html`), the bare app address ("/", no tab, level or
#' other parameter in the URL) opens Home instead; links that name a tab or carry
#' parameters are unchanged.
#' @param home_html Optional path to a trusted HTML fragment for the Home page.
#'   If NULL or absent, Home and logo navigation are disabled. The package
#'   example is `system.file("home", "home.html", package = "RiboCrypt")`.
#' @param metadata a path to csv or a data.table of metadata columns,
#' must contain a "Run" column to merge IDs to ORFik experiments.
#' It is used in the metabrowser tab for grouping of samples.
#' @param all_exp_meta a data.table, default:
#' \code{all_exp[grep("all_samples-", name),]}. Can also be NULL, to ignore
#' the metabrowser completly.
#' It is the subset of all_exp which are collections (the set of
#' all experiments per organism), this will be fed to the metabrowser, while
#' remaining all_exp are used in all other modules.
#' @param columns_to_show character vector of metadata columns shown in the
#' metadata table tab.
#' @details For faster first Observatory display, the Plotly library is loaded
#'   when collections are available (`session_cached`: downloaded with the page, run by each
#'   session right after it connects, so neither the first paint nor the Shiny connection
#'   wait for it; served from a content-versioned URL with a one-year immutable Cache-Control,
#'   so returning visitors load it from the browser cache without a request). Set
#'   `options(ribocrypt.observatory_plotly_preload = "session")` for the same from Plotly's
#'   plain dependency URL, `"cached"` for the cached URL as a deferred script in the page,
#'   `"defer"` for a deferred script in the page, `"eager"` for a blocking one, `"prefetch"` for a
#'   download only, or `"none"` to disable this preload. Set
#'   `options(ribocrypt.umap_webgl = FALSE)` to use the SVG compatibility path.
#'   The app-level Shiny cache (bindCache, shared by sessions) holds
#'   `options(RiboCrypt.app_cache_mb = 1024)` MB (Shiny's default of 200 MB evicted the megabrowser
#'   table and heatmap of one human gene, so a second session recomputed them).
#' @param prerender character, pre-render level of the app, default
#'   \code{getOption("RiboCrypt.prerender", "default")}:\cr
#'   - "default" : pre-render the pages most visitors open, once per process: Home atlas data,
#'   Atlas in numbers, the Translons atlas and the table of the default species, the gene card of the
#'   default gene and the QC library page of the default collection; module servers of Select, Gene card
#'   and Translons are built in idle time of every session.\cr
#'   - "none" : nothing is pre-rendered or preloaded, at process start or in idle time: the fastest start,
#'   every page computes on its first visit.\cr
#'   - "all" : "default" plus the QC collection and study tabs, the other Translons atlas figures
#'   (counts, phone).\cr
#'   Each item reports one line at start ("Atlas in numbers pre-rendered (4.1 s)", "... skipped (lazy)",
#'   "... not available: <reason>") and a total line follows the last one. The per-item options
#'   (e.g. \code{options(RiboCrypt.census_prerender = FALSE)}, \code{ribocrypt.translon_preload},
#'   \code{ribocrypt.gene_card_preload}, \code{RiboCrypt.qc_prerender}) win over the level when set.\cr
#'   Per-item switches: a named logical vector or list of items (rc_prerender_items(); alias "ortholog"),
#'   optionally with "level", e.g. \code{options(RiboCrypt.prerender = c(ortholog = FALSE))} keeps the
#'   "default" level without the ortholog table (7-10 s after "Listening"). A switch wins over the item option.
#' @param access_control NULL for legacy public operation, or configuration from
#'   `ribocrypt_access_control()` for gateway-authenticated, permission-filtered sessions.
#' @param experimental_unlock NULL (default) or the shared unlock code for private /
#'   experimental features (currently the explainability mode). NULL keeps them locked
#'   and shows no unlock box. A single string, or preferably
#'   \code{experimental_unlock_file(path)} (file readable only by the app user). When
#'   NULL, read from \code{options(RiboCrypt.experimental_unlock_file = path)},
#'   \code{options(RiboCrypt.experimental_unlock = value)}, or the environment variables
#'   \code{RIBOCRYPT_EXPERIMENTAL_UNLOCK_FILE} / \code{RIBOCRYPT_EXPERIMENTAL_UNLOCK}.
#'   Only a salted HMAC-SHA256 of the code is kept (the plain option / environment
#'   value is cleared); users type the code in the browser or observatory settings
#'   to unlock the features for their session only.
#' @import shiny bslib ORFik NGLVieweR ggplot2 fst rclipboard data.table
#' @importFrom Biostrings strsplit width
#' @importFrom GenomeInfoDb seqlevelsStyle seqlevelsStyle<-
#' @importFrom shinycssloaders withSpinner
#' @importFrom markdown mark_html
#' @importFrom shinyjqui jqui_resizable jqui_draggable
#' @importFrom shinyjs click useShinyjs hideElement showElement
#' @importFrom shinyWidgets prettySwitch
#' @importFrom knitr knit
#' @importFrom stringr str_sub str_count
#' @importFrom httr GET write_disk
#' @importFrom DT datatable renderDT DTOutput formatStyle styleInterval
#' @importFrom grid grid.grabExpr
#' @importFrom rtracklayer BigWigFile
#' @importFrom writexl write_xlsx
#' @importFrom rlang %||%
#' @return RiboCrypt shiny app
#' @export
#' @examples
#' run_variable <- 1 # Ignore check test limit
#' ## Default run
#' # RiboCrypt_app()
#' ## Plot on start
#' # RiboCrypt_app(browser_options = c(plot_on_start = "TRUE"))
#' ## Init with an experiment and gene (you must of course have the experiment)
#'
#' # RiboCrypt_app(validate.experiments = FALSE,
#' #       browser_options = c(plot_on_start = "TRUE",
#' #                           default_experiment = "all_merged-Homo_sapiens_2024_8",
#' #                           default_gene = "ATF4-ENSG00000128272"))
#' # RiboCrypt_app(validate.experiments = FALSE, all_exp = all_exp,
#' # browser_options = c(plot_on_start = "TRUE",
#' #                    default_experiment = "human_all_merged_l50",
#' #                    default_gene = "RPL12-ENSG00000197958",
#' #                    default_isoform = "ENST00000361436",
#' #                    default_view_mode = "genomic"))
#' # RiboCrypt_app(validate.experiments = FALSE,
#' #       browser_options = c(plot_on_start = "TRUE",
#' #                           default_experiment = "all_merged-Saccharomyces_cerevisiae",
#' #                           default_gene = "EFM5-YGR001",
#' #                           default_view_mode = "genomic"))
RiboCrypt_app <- function(
  validate.experiments = TRUE,
  options = list("launch.browser" = ifelse(interactive(), TRUE, FALSE)),
  all_exp = list.experiments(validate = validate.experiments),
  browser_options = c(), init_tab_focus = "browser",
  metadata = NULL, all_exp_meta = all_exp[grep("all_samples-", name), ],
  columns_to_show = c("study_accession", "Run", "ScientificName", "sample_title", "BioProject",
                       "YEAR", "LIBRARYTYPE", "REPLICATE", "CONDITION", "INHIBITOR",
                       "BATCH", "TIMEPOINT", "TISSUE", "CELL_LINE", "GENE", "FRACTION",
                       "Cancer_type", "Cell_model", "Cell_type",
                       "Organ_system", "Sex", "Life_stage"),
  access_control = NULL, home_html = NULL, experimental_unlock = NULL,
  prerender = getOption("RiboCrypt.prerender", "default")
) {
  prerender <- rc_prerender_check(prerender)
  experimental_unlock <- experimental_unlock_setup(experimental_unlock)
  if (!is.null(access_control)) {
    return(rc_access_app(access_control, list(options = options, metadata = metadata,
      all_exp_meta = if (missing(all_exp_meta)) NULL else all_exp_meta,
      browser_options = browser_options, init_tab_focus = init_tab_focus,
      columns_to_show = columns_to_show, validate.experiments = validate.experiments,
      home_html = home_html, experimental_unlock = experimental_unlock, prerender = prerender)))
  }
  .rc_experimental_env$configured <- !is.null(experimental_unlock)
  home_enabled <- is.character(home_html) && length(home_html)==1L && !is.na(home_html) && file.exists(home_html)
  if (!home_enabled && identical(init_tab_focus,"home")) init_tab_focus <- "browser"
  .rc_experimental_env$unlock_on_home <- home_enabled
  # Init log + pre-render level (rc_init_log.R): one line per start-up item, level -> items in rc_prerender_items()
  rc_init_log_start(prerender, quiet = !is.null(rc_access_context()))
  rc_parameter_setup()
  rc_app_cache_setup()
  rc_dt_threads_setup()  # data.table threads of the app process (options(RiboCrypt.dt_threads))
  ui_clock <- rc_init_clock()
  if (home_enabled) shiny::addResourcePath("rc-home",system.file("home",package="RiboCrypt"))
  analysis_tabs <- analysis_ui("Analysis", all_exp, browser_options, libs, metadata)
  # User interface
  ui <- tagList(
    rc_landing_script(home_enabled),  # "/" lands on Home (R/rc_landing.R); must run before any script that reads the hash
    rc_early_tab_script(),  # "#<tab>" URLs open their tab while the page loads (speed budget)
    rc_first_render_script(),  # input$rc_first_render: the landing tab has rendered (idle work for hidden pages waits)
    rc_selectize_type_replace_script(),  # single selectize boxes: typing replaces the value (no Backspace first)
    rc_selectize_server_value_script(),  # server-side selectize updates show the value before the choices arrive
    rc_no_webgl_notice_script(),  # one "no WebGL" notice instead of plotly's overlay per graph (QA 2026-12-12 #20)
    rc_home_preload_ui(home_enabled, all_exp, metadata, all_exp_meta$name),  # atlas data in the page
    plotly_startup_dependencies(browser_options[["plot_on_start"]]),
    rc_observatory_plotly_preload(!is.null(all_exp_meta) && nrow(all_exp_meta) > 0L,
                                   browser_options[["plot_on_start"]]),
    rc_header_styling(),
    rc_table_css(),
    rc_table_scroll_script(),  # opening a column filter keeps the horizontal scroll
    rc_header_image(),
    rc_page_group_assets(),  # phase 4: views of one page (Single locus modes, Meta-loci views)
    helper_button_redirect_call(),
    navbarPage(
      id = "navbarID",
      lang = "en",
      windowTitle = "RiboCrypt",
      title = rc_title(home_enabled),
      theme = rc_theme(),
      selected = init_tab_focus,
      collapsible = TRUE,  # narrow screens: the menu folds into a toggle (rc_context_bar_js() closes it after a choice)
      # row 2: active species / selection / gene + app search (rc_context_bar.R); hidden on Home
      header = rc_context_bar_ui(app_search_ui("app_search"),
        report = rc_subset_report_button_ui("subset_report", link = TRUE, class = "rc-ctx-edit rc-ctx-report")),
      if (home_enabled) rc_home_ui(home_html, all_exp, metadata),
      # App v2 (PLAN.md, PLAN_PHASE2.md section 1): Select -> levels. Tab values are unchanged (old URLs);
      # removed pages redirect (rc_legacy_tab_redirects()).
      observatory_ui("observatory", all_exp_meta, browser_options, metadata = metadata),
      navbarMenu("Single locus", icon = icon("dna"),
        rc_with_share_link(gene_card_ui("gene_card"), "share_gene_card"),  # phase 3 F1: gene atlas card (tab value "gene_card")
        # phase 4: Tracks and Heatmap are plot modes of ONE Single-locus page (rc_page_groups.R); tab values unchanged
        rc_page_group_member(browser_ui("browser", all_exp, browser_options, names_init, libs), "locus"),
        rc_page_group_member(rc_with_share_link(browser_allsamp_ui(
          "browser_allsamp", all_exp_meta, browser_options, metadata,
          names_init_meta
        ), "share_single_locus"), "locus"),
        # link audit 2026-12-16: "Copy comparison link" (reference, isoforms, comparators incl. none, tracks, settings)
        rc_with_share_link(ortholog_ui("ortholog"), "share_ortholog", label = "Copy comparison link")),
      # phase 4: one Meta-loci page with three views (coverage meta-loci, stop codons, start codons). The legacy
      # single-experiment Motif metaplot page is removed (old links open Meta-loci, rc_legacy_tab_redirects()).
      !!!rc_metaloci_tabs(),
      navbarMenu("Global / differential", icon = icon("globe"),
        rc_with_share_link(global_ui("global"), "share_global"),
        analysis_tabs$translation,  # old "Differential expression" tab: redirected to global (C, T13)
        rc_with_share_link(codon_atlas_ui("codon_atlas"), "share_codon_atlas"),
        pathways_ui("pathways")),  # paper Fig. 6 (unpublished: experimental unlock, pathways_data.R)
      rc_with_share_link(predicted_translons_ui("predicted_translons", predicted_translons_experiments(all_exp)),
                         "share_translons"),
      rc_with_share_link(qc_explorer_ui("qc"), "share_qc"),
      metadata_ui("metadata", all_exp, all_exp_meta, title = "Data", extra_tabs = list(census_ui("census"), genomes_ui("genomes"))),
      tutorial_ui("tutorial", showcase = showcase_section_ui("showcase")),  # phase 4: the Showcase is a section of the Tutorial
      contact_ui("contact"),  # creators, feedback form, community (page_contact.R)
      bslib::nav_spacer(),
      rc_access_account_tab()
    )
  )
  rc_init_log_add("App UI", "done", rc_init_clock(ui_clock), verb = "built")
  rc_init_log_passive()

  # Species pairing (species_pairing.R): collection all_samples-<Org> <-> merged track all_merged-<Org>,
  # built once; off with browser_options["species_pairing"] = "FALSE" or options(RiboCrypt.species_pairing = FALSE)
  species_pairing_on <- rc_species_pairing_enabled(browser_options)
  species_pairings <- rc_species_pairings(data.table(
    name = c(as.character(all_exp$name), as.character(all_exp_meta$name)),
    libtypes = c(as.character(all_exp$libtypes %||% rep(NA_character_, nrow(all_exp))),
                 rep(NA_character_, nrow(all_exp_meta)))), species_pairing_on)
  server <- function(input, output, session) {
    rc_init_note_activity()  # deferred start-up pre-renders wait while a visitor is served (rc_init_queue_wait())
    session$onFlushed(rc_init_note_activity, once = FALSE)
    experimental_session_init(session, experimental_unlock)
    # prewarms of hidden pages wait for the landing tab's first render; so do the deferred start-up pre-renders
    rc_init_session_start(session, rc_first_render_gate(input, session))
    rc_plotly_session_load(session, isTRUE(nrow(all_exp_meta) > 0L) && !isTRUE(as.logical(browser_options[["plot_on_start"]])))
    reactive_url(home_enabled)
    org_and_study_changed_checker(input, output, session)
    on_first_tab(input, "tutorial", function() tutorial_server("tutorial"))
    # App v2 shared state: one rc_subset for every level, view requests between tabs.
    v2 <- rc_app_v2_state()
    # Single locus > Tracks draws the selection (one track per group) and answers track view requests
    rv <- browser_server(
      "browser", all_exp, without_readlengths_env, df,
      experiments, tx, cds, libs, org, gene_name_list,
      rv, browser_options, templates = templates,
      selection = list(subset = v2$subset, collection = v2$collection, request = v2$request, shown = v2$tracks_subset,
                       known_runs = selection_tracks_known_runs_fn(metadata))
    )
    rc_context_bar_server(input, output, session, v2, gene_index = gene_name_list)
    # One species for all pages: wheel / Select / Tracks / Translons write v2$species, the others follow
    if (species_pairing_on) rc_species_sync_server(session, v2, rv, df, species_pairings,
                                                   default_collection = unname(browser_options["default_experiment_meta"]))
    rc_locus_mode_sync_server(input, session, v2, browser_genes = gene_name_list)  # phase 4: one locus across Tracks / Heatmap
    # phase 3 workflow (builder W, rc_flow.R): back-link, table row actions, onboarding, link notices
    rc_flow_server(input, output, session, v2, metadata = metadata, all_exp = all_exp,
                   gene_index = gene_name_list, browser_options = browser_options, home_enabled = home_enabled)
    url_query <- shiny::isolate(shiny::getQueryString())
    session$userData$rc_url_query <- url_query  # start query for modules that open later (the URL is rewritten by then)
    url_hash <- shiny::isolate(session$clientData$url_hash)
    url_request <- rc_view_request_from_url(url_query, url_hash)
    url_collection <- rc_url_collection(url_query, all_exp_meta$name)
    # libraries of the link that this app does not have (a later release) are named and left out, never replaced
    url_checked <- rc_link_check_runs(url_request, metadata$Run)
    url_request <- url_checked$request
    url_collection <- rc_link_selection_collection(url_request, url_collection, all_exp_meta$name,
                                                   unname(browser_options["default_experiment_meta"]))
    # Old Select > Browse links (#Observatory?obs_state=..., view "browser") open Single locus > Tracks
    # with the same locus and selection groups; their collection opens in Select (rc_legacy_browse_request())
    if (is.null(url_request)) {
      legacy <- parse_observatory_url(url_query, url_hash)
      url_request <- rc_legacy_browse_request(legacy, rc_collection_organism(legacy$exp, all_exp_meta))
      if (!is.null(url_request) && is.null(url_collection) && isTRUE(legacy$exp %in% all_exp_meta$name))
        url_collection <- legacy$exp
    }
    # a level link without the fields of its request (e.g. single_locus without locus) opens the level's page
    url_fallback <- if (is.null(url_request)) rc_url_level_fallback(url_query, url_hash)
    if (!is.null(url_request) || !is.null(url_collection) || !is.null(url_fallback)) {
      shiny::observe({
        # share links name their collection: open it in Select (and the megabrowser) first
        if (!is.null(url_collection)) v2$collection_request(list(name = url_collection, n = 1L))
        if (!is.null(url_request)) {
          rc_apply_view_request(v2, url_request, session)
          rc_link_collection_check_server(v2, url_request, url_collection)
          notice <- rc_view_request_subset_notice(url_request)  # hash-only selection: say so, never a silent fallback
          for (txt in c(notice, url_checked$notice)) shiny::showNotification(txt, type = "warning", duration = NULL)
        } else if (!is.null(url_fallback)) {
          rc_switch_tab(session, url_fallback$tab)
          if (!is.null(url_fallback$subtab))
            tryCatch(shiny::updateTabsetPanel(session, url_fallback$subtab$id, selected = url_fallback$subtab$selected), error = function(e) NULL)
        } else rc_switch_tab(session, "Observatory")
      }) |> shiny::bindEvent(input$navbarID, once = TRUE, ignoreNULL = TRUE)
    }
    # Home: a species click opens Single locus > Tracks on its merged track (default gene drawn on arrival) and
    # sets its collection for Select and the collection pages (Håkon 2026-12-08; before: Select was opened).
    if (home_enabled) {
      experimental_unlock_server(input, output, session, settings = FALSE)
      home_sel <- rc_home_server(input, output, session, all_exp, metadata, rv, collections = all_exp_meta$name)
      shiny::observeEvent(home_sel(), {
        t <- home_sel()
        go <- rc_home_click_target(t)  # Tracks on the merged track; Select only for a collection without one
        if (species_pairing_on) rc_species_set(v2, t$species, pending_collection = !is.null(t$collection))
        # the collection follows without opening Select: Select, context bar and collection pages show the species
        if (!is.null(t$collection)) rc_request_collection(v2, t$collection, session, switch_tab = identical(go$tab, "Observatory"))
        if (!identical(go$tab, "browser")) return()
        rv$genome <- "ALL"; rv$exp <- go$experiment
        rc_switch_tab(session, "browser")
      })
    }
    # Navbar search box (gene / translon / study / Run -> view request)
    rc_connect_level(v2, app_search_server("app_search", all_exp, metadata,
                                           gene_index = if (species_pairing_on) rc_species_search_index(v2, df, gene_name_list) else gene_name_list,
                                           collection = shiny::reactive(v2$collection())), session = session)
    rc_share_link_servers(input, v2)
    rc_link_canonical_server(input, session, v2)  # address bar = link of the resolved view (app_link_state.R)
    # phase 3 feature pages (F2): selection report, atlas in numbers, showcase (rc_select_request.R)
    rc_connect_feature(v2, rc_subset_report_server("subset_report", v2$subset, metadata, v2$collection), session)
    on_first_tab(input, "genomes", function() rc_connect_feature(v2, genomes_server(  # Data > Genomes (species_info.csv)
      "genomes", all_exp, metadata, all_exp_meta$name), session))
    if (!is.null(metadata)) {
      on_first_tab(input, "census", function() rc_connect_feature(v2, census_server(
        "census", metadata, all_exp, all_exp_meta$name, collection = v2$collection), session))
      on_first_tab(input, "tutorial", function() rc_connect_feature(v2, showcase_server(
        "showcase", metadata, all_exp_meta$name, collection = v2$collection), session))
    }
    if (nrow(all_exp_meta) > 0) {
      collection_pages <- function(input, output, session, df,
                                   all_exp, names_init, tx_init, cds_init,
                                   exp_init, exps_dir, metadata,
                                   browser_options) {
        url_state <- parse_observatory_url(
          shiny::isolate(shiny::getQueryString()), shiny::isolate(session$clientData$url_hash)
        )
        # a share link's collection= also opens the megabrowser / levels on that collection
        if (!is.null(url_collection) && is.null(url_state$exp)) url_state <- c(as.list(url_state), list(exp = url_collection))
        url_init <- observatory_url_collection_init(url_state, all_exp$name, exp_init, exps_dir)
        if (!is.null(url_init)) {
          exp_init <- url_init$df
          names_init <- url_init$names
          tx_init <- url_init$tx
          cds_init <- url_init$cds
          browser_options["default_experiment_meta"] <- name(exp_init)
        }
        org_and_study_changed_checker_collection(input, output, session)
        # The levels use the Observatory's collection once it is open, else the megabrowser's.
        shiny::observe(if (is.null(shiny::isolate(v2$collection()))) v2$collection(df()))
        level_collection <- shiny::reactive(v2$collection() %||% df())
        on_first_tab(input, "MegaBrowser", function() {
          mb <- browser_allsamp_server(
            "browser_allsamp", all_exp, df, experiments,
            gene_name_list, tx, cds, org,
            metadata, browser_options, rv, templates = templates,
            subset = v2$subset, request = v2$request
          )
          rc_connect_level(v2, mb, subset_to = "clusters", session = session, level = "single_locus_megabrowser")
        }, prewarm = rc_megabrowser_prewarm_delay(), prewarm_on = "tutorial")
        on_first_tab(input, "Observatory", function() {
          obs <- observatory_server(
            "observatory", all_exp, df, experiments,
            gene_name_list, tx, cds, org,
            metadata, browser_options, rv,
            templates = templates,
            clusters = v2$clusters, subset_in = v2$subset_back, request = v2$request,
            collection_request = v2$collection_request, gene = v2$gene
          )
          shiny::observe(v2$subset(obs$subset())) |> shiny::bindEvent(obs$subset(), ignoreNULL = FALSE, ignoreInit = TRUE)
          shiny::observe(v2$collection(obs$collection())) |> shiny::bindEvent(obs$collection())
          # Level chooser: switch to the level's tab; the module reads the shared subset.
          shiny::observe({
            lv <- obs$level()
            shiny::req(lv$level %in% names(rc_level_tabs()))
            rc_switch_tab(session, rc_level_chooser_tab(lv$level))
          }) |> shiny::bindEvent(obs$level())
        }, prewarm = rc_observatory_prewarm_delay())
        on_first_tab(input, "metalocus", function() {
          ml <- metalocus_server("metalocus", subset = v2$subset, collection = level_collection,
                                 metadata = metadata, browser_options = browser_options,
                                 request = v2$request)
          rc_connect_level(v2, ml, session = session)
        })
        on_first_tab(input, "global", function() {
          gl <- global_server("global", subset = v2$subset, collection = level_collection,
                              metadata = metadata, browser_options = browser_options,
                              extra_metrics = v2$metrics)
          rc_connect_level(v2, gl, session = session)
          # A gene clicked on the Differential tab becomes the app's gene (context bar), C / T13
          if (shiny::is.reactive(gl$gene)) shiny::observeEvent(gl$gene(), v2$gene(c(gl$gene()[c("id", "label")], list(input = "global-de"))))
        })
        on_first_tab(input, "codon_atlas", function() {
          ca <- codon_atlas_server("codon_atlas", subset = v2$subset, collection = level_collection,
                                   metadata = metadata, request = v2$request)
          rc_connect_level(v2, ca, session = session, level = "codon_atlas")
        })
        on_first_tab(input, "pathways", function() {
          pw <- pathways_server("pathways", subset = v2$subset, collection = level_collection, metadata = metadata, state = v2)
          rc_connect_level(v2, pw, session = session)
        })
        on_first_tab(input, "stop_atlas", function() {  # phase 3 F3
          sa <- stop_atlas_server("stop_atlas", subset = v2$subset, collection = level_collection,
                                  metadata = metadata, request = v2$request)
          rc_connect_level(v2, sa, session = session, level = "stop_atlas")
        })
        on_first_tab(input, "tis_atlas", function() {  # phase 3 F3
          ta <- tis_atlas_server("tis_atlas", subset = v2$subset, collection = level_collection,
                                 metadata = metadata, request = v2$request)
          rc_connect_level(v2, ta, session = session, level = "tis_atlas")
        })
        on_first_tab(input, "ortholog", function() {
          og <- ortholog_server("ortholog", subset = v2$subset, collection = level_collection,
                                metadata = metadata, browser_options = browser_options,
                                all_exp = all_exp_full, exps_dir = exps_dir, request = v2$request)
          rc_connect_level(v2, og, session = session, level = "ortholog")
        })
        on_first_tab(input, "gene_card", function() {  # phase 3 F1
          gc <- gene_card_server("gene_card", subset = v2$subset, collection = level_collection,
                                 metadata = metadata, gene = v2$gene, browser_options = browser_options,
                                 request = v2$request)
          rc_connect_level(v2, gc, session = session, level = "gene_card")
        }, prewarm = rc_gene_card_prewarm_delay())  # module + start gene card built and drawn in idle time (speed_gene_card.R)
        on_first_tab(input, "qc", function() {
          qc <- qc_explorer_server("qc", subset = v2$subset, collection = level_collection,
                                   metadata = metadata, browser_options = browser_options,
                                   request = v2$request)
          rc_connect_level(v2, qc, session = session)
        })
        on_first_tab(input, "Predicted Translons", function() {
          tr <- predicted_translons_server("predicted_translons", all_exp_full, browser_options,
                                           subset = v2$subset, collection = level_collection,
                                           request = v2$request, metadata = metadata,
                                           species = if (species_pairing_on) v2$species else NULL)
          rc_connect_level(v2, tr, session = session, level = "translons")
        }, prewarm = rc_translon_module_prewarm_delay())  # module servers built in idle time (~0.3 s of the first visit)
      }
      all_exp_full <- all_exp
      on_first_tab(input, c("MegaBrowser", "Observatory", "metalocus", "global", "ortholog", "qc",
                            "Predicted Translons", "codon_atlas", "gene_card", "stop_atlas", "tis_atlas", "pathways"), function() {
        collection_pages(input, output, session,
                         df = df_meta,
                         all_exp = all_exp_meta,
                         names_init = names_init_meta,
                         tx_init = tx_init_meta,
                         cds_init = cds_init_meta,
                         exp_init = exp_init_meta,
                         exps_dir, metadata, browser_options)
      }, prewarm = rc_observatory_prewarm_delay())

    } else {
      print("No collections given, ignoring MegaBrowser, Observatory and the app v2 levels.")
      on_first_tab(input, "Predicted Translons", function() {
        rc_connect_level(v2, predicted_translons_server("predicted_translons", all_exp, browser_options,
                                                        request = v2$request), session = session,
                         level = "translons")
      }, prewarm = rc_translon_module_prewarm_delay())
    }
    on_first_tab(input, "Translation", function() {
      translation_server("translation", browser_options, all_exp)
    })
    on_first_tab(input, c("Samples", "Studies"),
      function() rc_connect_feature(v2, metadata_server(
        "metadata", all_exp, metadata, all_exp_meta, browser_options, request = v2$request
      ), session))

    rc_session_log(this_time_before)
  }
  # The page HTML, rendered once per process (cache_static_app_ui()), is rendered right after "Listening" instead of
  # on the first visitor's request (~1.3-2 s of that visit); first in the deferred queue
  page <- new.env(parent = emptyenv())
  rc_init_step(item = "page", defer = TRUE, expr = rc_page_prerender(page$app))
  # Closures of a load_all() package are byte-compiled by R's JIT inside the first visitor's request (speed_bytecompile.R)
  rc_init_step(item = "bytecompile", defer = TRUE, expr = rc_bytecompile_run())
  # Process-wide pre-renders (prerender_pages.R): each logs one line; the level / item options decide which run
  rc_app_prerender(all_exp, all_exp_meta, metadata, browser_options)
  # Async heatmaps (rc_async_task.R): the worker pool starts with the app and stops with it (option off: NULL)
  app <- shinyApp(ui, server, options = options, onStart = rc_async_app_onstart(metadata))
  attr(app, "ribocrypt_ui") <- ui
  # The UI is a static tag list (Home included: its selectize inputs get their choices from the server),
  # so the rendered page is cached: rendering takes ~1.4 s of the single R process per page load.
  app <- rc_static_asset_route(app)  # Plotly under a content-versioned URL with a 1-year Cache-Control ("cached" preload mode)
  if (is.null(rc_access_context())) app <- rc_blob_route(app)  # binary heatmap matrices over HTTP (speed_blob_route.R)
  if (is.null(rc_access_context()) && rc_static_ui_cache_enabled()) app <- cache_static_app_ui(app)
  app <- rc_activity_route(app)  # a page request pauses the deferred start-up pre-renders (rc_init_queue_wait())
  page$app <- app
  rc_init_log_finish()
  app
}
