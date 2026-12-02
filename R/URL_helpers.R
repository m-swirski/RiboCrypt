#' Make URL from shiny reactive input
#' @noRd
make_url_from_inputs <- function(input, session, library = input$library) {
  host <- getHostFromURL(session)
  parameters <- make_url_from_inputs_parameters(input, library = library)
  page <- getPageFromURL(session, with_hash = TRUE)

  # Now combine
  url <- paste0(host, parameters, page)
  cat(paste("URL:", url), sep = "\n")
  return(url)
}

getPageFromURL <- function(session = NULL, url = session$clientData$url_hash,
                           with_hash = FALSE) {
  hash_raw <- url
  if (is.null(hash_raw) || length(hash_raw) == 0 || is.na(hash_raw)) {
    hash <- ""
  } else {
    hash <- utils::URLdecode(sub("^#", "", hash_raw))
    if (is.na(hash) || length(hash) == 0) hash <- ""
  }
  page <- strsplit(hash, "\\?", fixed = FALSE)[[1]][1]
  if (is.null(page) || length(page) == 0 || is.na(page)) page <- ""
  if (with_hash) page <- ifelse(page == "", "", paste0("#", page))
  return(page)
}

getHostFromURL <- function(session) {
  host <- session$clientData$url_hostname
  if (host == "ribocrypt.org") {
    host <- paste0("https://", host)
  } else if (host == "ribocrypt.neutrino.re") {
    host <- paste0("https://", host, "/app/ribocrypt")
  } else { # Else local user / other server
    port <- session$clientData$url_port
    pathname <- sub("/$", "", session$clientData$url_pathname)
    protocol <- session$clientData$url_protocol %||% "http:"
    port <- if (length(port) && nzchar(port)) paste0(":", port) else ""
    host <- paste0(protocol, "//", host, port, pathname)
  }
  return(host)
}

make_url_from_inputs_parameters <-function(input, go = TRUE, settings = "/?",
                                           library = input$library) {
  library <- as.character(library)
  library <- library[!is.na(library) & nzchar(library)]
  paste0(settings,
  # c() drops the optional (NULL) parameters, so the URL has no empty "&&" fields
  paste(c(paste("dff", input$dff, sep = "="),
        paste("gene", input$gene, sep = "="),
        paste("tx", input$tx, sep = "="),
        paste("library", paste(library, collapse = ","), sep = "="),
        paste("unique_align", paste(input$unique_align, collapse = ","), sep = "="),
        if (isTRUE(input$dual_mappers)) paste("dual_mappers", TRUE, sep = "="),
        paste("display_mode", input$display_mode %||% "manual", sep = "="),
        paste("frames_type", input$frames_type, sep = "="),
        paste("kmer", input$kmer, sep = "="),
        paste("log_scale", input$log_scale, sep = "="),
        paste("log_scale_protein", input$log_scale_protein, sep = "="),
        paste("extendLeaders", input$extendLeaders, sep = "="),
        paste("extendTrailers", input$extendTrailers, sep = "="),
        paste("viewMode", input$viewMode, sep = "="),
        paste("other_tx", input$other_tx, sep = "="),
        paste("add_uorfs", input$add_uorfs, sep = "="),
        paste("add_translon", input$add_translon, sep = "="),
        paste("add_translons_transcode", input$add_translons_transcode, sep = "="),
        paste("genomic_region", sub("\\+;", "p;", sub("\\+$", "p", input$genomic_region)), sep = "="),
        paste("zoom_range", sub("\\+$", "p", input$zoom_range), sep = "="),
        paste("y_range", utils::URLencode(input$y_range %||% "auto", reserved = TRUE), sep = "="),
        paste("local_y_max", input$local_y_max %||% TRUE, sep = "="),
        paste("customSequence", input$customSequence, sep = "="),
        paste("phyloP", input$phyloP, sep = "="),
        paste("mapability", input$mapability, sep = "="),
        if (isTRUE(input$mappability_shading)) paste("mappability_shading", TRUE, sep = "="),
        if (isTRUE(input$exon_strip)) paste("exon_strip", TRUE, sep = "="),
        if (isTRUE(input$explain_mode) && experimental_feature_enabled(feature = "explain"))
          paste("explain_mode", TRUE, sep = "="),
        paste("colors", input$colors, sep = "="),
        paste("summary_track", input$summary_track, sep = "="),
        paste("summary_track_type", input$summary_track_type, sep = "="),
        paste("collapsed_introns_width", input$collapsed_introns_width, sep = "="),
        paste("collapsed_introns", input$collapsed_introns, sep = "="),
        paste("go", go, sep = "=")),
        collapse = "&"))
}

clipboard_url_text <- function(input, session,
                               mode = c("browser", "observatory"),
                               libraries = NULL,
                               observatory = NULL) {
  `%||%` <- function(x, y) if (is.null(x)) y else x
  resolve <- function(x) {
    if (is.function(x)) x() else x
  }

  mode <- match.arg(mode)
  if (mode == "browser") {
    selected_libraries <- libraries %||% input$library
    return(make_url_from_inputs(input, session, library = selected_libraries))
  }

  observatory <- observatory %||% list()
  state <- resolve(observatory$state)
  if (is.null(state)) {
    state <- observatory_state_from_inputs(
      selected_experiment = resolve(observatory$selected_experiment),
      color_by = resolve(observatory$color_by),
      view = "browser",
      browser = observatory_capture_browser_settings(input),
      selections = list(
        index = resolve(observatory$selection_index),
        plot_selections = resolve(observatory$library_selections),
        data_table_selections = resolve(observatory$data_table_selections %||% observatory$library_selections),
        labels = resolve(observatory$library_selection_labels),
        active_selection_id = resolve(observatory$active_selection_id)
      )
    )
  }

  make_observatory_url(state, session)
}

clipboard_copy_handler <- function() {
  shiny::singleton(shiny::tags$script(shiny::HTML("
    if (!window.RiboCryptCopyUrlHandlerInstalled) {
      window.RiboCryptCopyUrlHandlerInstalled = true;
      Shiny.addCustomMessageHandler('ribocrypt-copy-url', function(message) {
        var text = message.text || '';
        var resultInputId = message.resultInputId || 'clipboard_copy_result';
        var report = function(ok, error) {
          if (window.Shiny && Shiny.setInputValue) {
            Shiny.setInputValue(resultInputId, {
              ok: ok,
              n: text.length,
              error: error || '',
              nonce: Math.random()
            }, {priority: 'event'});
          }
        };
        var fallbackCopy = function() {
          var el = document.createElement('textarea');
          el.value = text;
          el.setAttribute('readonly', '');
          el.style.position = 'fixed';
          el.style.top = '-1000px';
          document.body.appendChild(el);
          el.select();
          try {
            var ok = document.execCommand('copy');
            document.body.removeChild(el);
            report(ok, ok ? '' : 'document.execCommand(copy) returned false');
          } catch (err) {
            document.body.removeChild(el);
            report(false, err && err.message ? err.message : String(err));
          }
        };
        if (navigator.clipboard && window.isSecureContext) {
          navigator.clipboard.writeText(text).then(function() {
            report(true, '');
          }).catch(function(err) {
            fallbackCopy();
          });
        } else {
          fallbackCopy();
        }
      });
    }
  ")))
}

clipboard_url_button <- function(input, session,
                                 mode = c("browser", "observatory"),
                                 libraries = NULL,
                                 observatory = NULL) {
  mode <- match.arg(mode)
  clip_button_id <- if (!is.null(session$ns) && is.function(session$ns)) {
    session$ns("clip_button")
  } else {
    "clip_button"
  }
  tooltip <- if (mode == "observatory") {
    "Get URL to share observatory state. Copied to clipboard (ctrl+v to paste)"
  } else {
    "Get URL to share for this plot. Copied to clipboard (ctrl+v to paste)"
  }
  shiny::tagList(
    clipboard_copy_handler(),
    shiny::actionButton(
      inputId = clip_button_id,
      label = "Get URL",
      icon = shiny::icon("clipboard"),
      title = tooltip
    )
  )
}

observatory_compact_selections <- function(selections) {
  `%||%` <- function(x, y) if (is.null(x)) y else x
  if (is.null(selections) || !is.list(selections)) {
    return(list(active = "1", order = "1", labels = list("1" = ""), runs = character(),
                p = list("1" = integer()), d = list("1" = integer())))
  }

  ids <- as.character(selections$index %||% names(selections$plot_selections %||% list("1" = NULL)))
  if (length(ids) == 0) ids <- "1"
  plot_sel <- selections$plot_selections %||% list()
  data_sel <- selections$data_table_selections %||% list()
  labels <- selections$labels %||% list()
  active <- as.character(selections$active_selection_id %||% ids[1])
  if (!(active %in% ids)) active <- ids[1]

  all_runs <- unique(unlist(c(plot_sel[ids], data_sel[ids]), use.names = FALSE))
  all_runs <- all_runs[!is.na(all_runs) & nzchar(all_runs)]
  run_to_idx <- stats::setNames(seq_along(all_runs), all_runs)

  encode_idx <- function(x) {
    if (is.null(x) || length(x) == 0) return(integer())
    as.integer(run_to_idx[as.character(x)])
  }

  p <- setNames(lapply(ids, function(selection_id) encode_idx(plot_sel[[selection_id]])), ids)
  d <- setNames(lapply(ids, function(selection_id) encode_idx(data_sel[[selection_id]])), ids)
  lb <- setNames(lapply(ids, function(selection_id) as.character(labels[[selection_id]] %||% "")), ids)

  list(active = active, order = ids, labels = lb, runs = all_runs, p = p, d = d)
}

observatory_expand_selections <- function(compact) {
  `%||%` <- function(x, y) if (is.null(x)) y else x
  if (is.null(compact) || !is.list(compact)) return(NULL)
  ids <- as.character(compact$order %||% character())
  if (length(ids) == 0) ids <- "1"
  runs <- as.character(compact$runs %||% character())
  labels <- compact$labels %||% list()
  p <- compact$p %||% list()
  d <- compact$d %||% list()

  decode_idx <- function(idx) {
    idx <- suppressWarnings(as.integer(idx))
    idx <- idx[!is.na(idx) & idx > 0 & idx <= length(runs)]
    runs[idx]
  }

  plot_sel <- setNames(lapply(ids, function(selection_id) decode_idx(p[[selection_id]])), ids)
  data_sel <- setNames(lapply(ids, function(selection_id) decode_idx(d[[selection_id]])), ids)
  labels_out <- setNames(lapply(ids, function(selection_id) as.character(labels[[selection_id]] %||% "")), ids)
  active <- as.character(compact$active %||% ids[1])
  if (!(active %in% ids)) active <- ids[1]

  list(
    index = ids,
    plot_selections = plot_sel,
    data_table_selections = data_sel,
    labels = labels_out,
    active_selection_id = active
  )
}

observatory_state_from_inputs <- function(
  selected_experiment,
  color_by,
  view = c("umap", "browser")[1],
  browser = list(),
  selections = list()
) {
  `%||%` <- function(x, y) if (is.null(x)) y else x
  view <- tolower(as.character(view)[1])
  if (!view %in% c("umap", "browser")) view <- "umap"
  state <- list(
    v = 1L,
    exp = as.character(selected_experiment %||% ""),
    color_by = as.character(color_by %||% character()),
    view = view,
    browser = browser,
    selections = observatory_compact_selections(selections)
  )
  state
}

make_observatory_url_state_param <- function(state) {
  json <- jsonlite::toJSON(state, auto_unbox = TRUE, null = "null")
  raw <- charToRaw(json)
  compressed <- memCompress(raw, type = "gzip")
  encoded <- jsonlite::base64_enc(compressed)
  encoded <- gsub("[\r\n]", "", encoded)
  # URL-safe base64 without padding to keep payload short and fragment-safe.
  encoded <- chartr("+/", "-_", encoded)
  sub("=+$", "", encoded)
}

parse_observatory_url_state_param <- function(x) {
  if (!is.character(x) || length(x) != 1L || is.na(x) || !nzchar(x)) return(NULL)
  # Support both legacy base64(JSON) and current base64url(gzip(JSON)).
  x_std <- chartr("-_", "+/", x)
  pad <- (4 - (nchar(x_std) %% 4)) %% 4
  if (pad > 0) x_std <- paste0(x_std, paste(rep("=", pad), collapse = ""))

  decoded <- tryCatch(jsonlite::base64_dec(x_std), error = function(e) NULL)
  if (is.null(decoded)) return(NULL)

  decoded_raw <- if (is.raw(decoded)) decoded else charToRaw(as.character(decoded))
  decoded_json_raw <- tryCatch(memDecompress(decoded_raw, type = "gzip"),
                               error = function(e) decoded_raw)
  decoded_chr <- tryCatch(rawToChar(decoded_json_raw), error = function(e) NULL)
  if (is.null(decoded_chr)) return(NULL)

  tryCatch({
    obj <- jsonlite::fromJSON(decoded_chr, simplifyVector = FALSE)
    observatory_validate_url_state(obj)
  }, error = function(e) NULL, warning = function(w) NULL)
}

parse_observatory_url_query <- function(query) {
  `%||%` <- function(x, y) if (is.null(x)) y else x
  if (is.null(query) || length(query) == 0) return(NULL)
  raw <- query[["obs_state"]]
  if (length(raw) == 0) return(NULL)
  state <- parse_observatory_url_state_param(raw[[1]])
  if (is.null(state)) return(NULL)

  out <- list(
    exp = as.character(state$exp %||% ""),
    color_by = as.character(state$color_by %||% character()),
    view = tolower(as.character(state$view %||% "umap")),
    browser = observatory_normalize_browser_settings(state$browser),
    selections = observatory_expand_selections(state$selections)
  )
  if (!out$view %in% c("umap", "browser")) out$view <- "umap"
  out
}

parse_observatory_url_hash <- function(hash) {
  if (is.null(hash) || !nzchar(hash)) return(NULL)
  clean_hash <- utils::URLdecode(sub("^#", "", hash))
  parts <- strsplit(clean_hash, "\\?", fixed = FALSE)[[1]]
  if (length(parts) < 2) return(NULL)

  hash_query <- tryCatch(shiny::parseQueryString(parts[2]), error = function(e) NULL)
  if (is.null(hash_query)) return(NULL)
  parse_observatory_url_query(hash_query)
}

parse_observatory_url <- function(query, hash = NULL) {
  parsed <- parse_observatory_url_query(query)
  if (!is.null(parsed)) return(parsed)
  parse_observatory_url_hash(hash)
}

make_observatory_url <- function(state, session) {
  host <- getHostFromURL(session)
  obs_state <- make_observatory_url_state_param(state)
  paste0(host, "/#Observatory?obs_state=", obs_state)
}

#' History entry of a tab switch: "?<query>#<tab>" (one entry; the query is empty for navbar clicks
#' and the request's share-link query after a view request)
#' @param tab character(1) navbar tab value
#' @param query character(1) or NULL, with or without the leading "?"
#' @return character(1)
#' @noRd
rc_history_entry <- function(tab, query = NULL) {
  q <- if (is.character(query) && length(query) == 1L && !is.na(query)) sub("#.*$", "", sub("^\\?", "", query)) else ""
  paste0("?", q, "#", tab)
}

#' Client: after Back / Forward (popstate) report the hash to Shiny. The browser fires "hashchange"
#' only when two entries differ in nothing but the hash; entries of view requests also differ in the query.
#' @noRd
rc_history_js <- function() {
  "if (!window.rcHistoryBound) { window.rcHistoryBound = true;
  window.addEventListener('popstate', function(){ if (window.jQuery) jQuery(window).trigger('hashchange'); }); }"
}

#' What a change of the navbar tab does to the browser history
#'
#' Before phase 3 a tab switch replaced the current entry with "?" and then pushed "#tab": Back
#' landed on an entry without a hash and nothing happened, and a share link's query was deleted
#' from the entry the user came from. Now: one push per switch; no entry when the URL already names
#' the tab (the switch came from Back / Forward or from the URL at start) or when Back returned to
#' the landing entry (no hash).
#' @param hash_tab character(1), tab named by the URL hash ("" when none)
#' @param nav_tab character(1), input$navbarID
#' @param landing_tab character(1) or NULL, the tab the session started on
#' @param pending NULL or list(query, mode = "push" / "replace") left by rc_apply_view_request()
#' @param from_history logical, the switch was made by the hash observer (Back / Forward)
#' @return list(mode = "none" / "push" / "replace", entry = character(1) or NULL)
#' @noRd
rc_history_action <- function(hash_tab, nav_tab, landing_tab = NULL, pending = NULL, from_history = FALSE) {
  none <- list(mode = "none", entry = NULL)
  if (!is.character(nav_tab) || length(nav_tab) != 1L || is.na(nav_tab) || !nzchar(nav_tab)) return(none)
  hash_tab <- rc_legacy_tab(hash_tab %||% "")
  if (identical(hash_tab, nav_tab) && is.null(pending)) return(none)
  if (isTRUE(from_history)) return(none)
  if (identical(hash_tab, "") && identical(nav_tab, landing_tab) && is.null(pending)) return(none)
  mode <- if (identical(pending$mode, "replace")) "replace" else "push"
  list(mode = mode, entry = rc_history_entry(nav_tab, pending$query))
}

#' Put a view request's share-link query in the address bar
#'
#' Called by rc_apply_view_request(). When the request switches tab, the query is left for the tab
#' observer of reactive_url() (session$userData$rc_nav_pending), so tab and query are ONE history
#' entry; a request inside the current tab replaces the query of the current entry. The request
#' read from the URL at start replaces the landing entry instead of adding one.
#' @param state rc_app_v2_state()
#' @param r rc_view_request
#' @param session root shiny session
#' @param tab target tab of the request
#' @return list(query, mode) (invisible), NULL when nothing was done
#' @noRd
rc_history_note_request <- function(state, r, session, tab = rc_view_request_tab(r)) {
  tryCatch({
    if (is.null(session) || is.null(session$userData)) return(invisible(NULL))
    col <- shiny::isolate(state$collection_request())$name %||%
      tryCatch(name(shiny::isolate(state$collection())), error = function(e) NULL)
    query <- sub("^[^?]*", "", app_share_link_url(r, "", collection = col))
    # Only the FIRST request of a session can be the one read from the URL. (The tab of a link is opened by
    # early_tab.js while the page loads, so no tab switch marks the session as "moved": without this flag the
    # first jump after arriving by a share link replaced the entry and Back left the app.)
    at_start <- !isTRUE(session$userData$rc_nav_moved) && !isTRUE(session$userData$rc_nav_request_seen) &&
      length(intersect(names(shiny::isolate(shiny::getQueryString(session))), c("level", "motif")))
    session$userData$rc_nav_request_seen <- TRUE
    out <- list(query = query, mode = if (at_start) "replace" else "push")
    if (identical(shiny::isolate(session$input$navbarID), tab)) {
      shiny::updateQueryString(rc_history_entry(tab, query), mode = "replace", session)
    } else session$userData$rc_nav_pending <- out
    invisible(out)
  }, error = function(e) invisible(NULL))
}

#' Make the URL field reactive to page given
#'
#' Currently does not support update of input fields other than selected page
#' @noRd
reactive_url <- function(home_enabled = FALSE) {
  with(rlang::caller_env(), {
    cat("Server startup: "); print(round(Sys.time() - time_before, 2))
    this_time_before <- Sys.time()

    # Page routing API. History (phase 3, T3): every tab switch is ONE pushed entry "?<query>#<tab>"
    # (rc_history_entry); Back / Forward change the hash, which only selects the tab (no new entry).
    observeEvent(session$clientData$url_hash, {
      # removed / renamed pages (app v2 phase 2) open their replacement: rc_legacy_tab_redirects()
      rawHash <- getPageFromURL(session)
      currentHash <- rc_legacy_tab(rawHash)
      if (!identical(rawHash, currentHash)) updateQueryString(paste0("#", currentHash), mode = "replace", session)
      if (identical(currentHash, "home") && !home_enabled) currentHash <- "browser"
      # Back to the landing entry (no hash): the tab the session started on
      if (identical(currentHash, "") && !is.null(input$navbarID) && !is.null(session$userData$rc_landing_tab))
        currentHash <- session$userData$rc_landing_tab
      if (is.null(input$navbarID) || (!is.null(currentHash) && !identical(currentHash, input$navbarID))){
        session$userData$rc_nav_from_history <- if (!is.null(input$navbarID)) currentHash
        freezeReactiveValue(input, "navbarID")
        updateNavbarPage(session, "navbarID", selected = currentHash)
      }
    }, priority = 1)
    # Back / Forward between entries whose queries differ fire no native "hashchange": tell Shiny
    shiny::insertUI("head", "beforeEnd", immediate = TRUE, session = session, ui = tags$script(HTML(rc_history_js())))
    observeEvent(input$navbarID, {
      if (is.null(session$userData$rc_landing_tab)) session$userData$rc_landing_tab <- input$navbarID
    }, priority = 2, once = TRUE)
    observeEvent(input$navbarID, {
      pending <- session$userData$rc_nav_pending  # set by rc_apply_view_request(): query (+ mode) of the request
      session$userData$rc_nav_pending <- NULL
      from_history <- identical(session$userData$rc_nav_from_history, input$navbarID)
      session$userData$rc_nav_from_history <- NULL
      action <- rc_history_action(getPageFromURL(session), input$navbarID, session$userData$rc_landing_tab,
                                  pending = pending, from_history = from_history)
      if (!identical(action$mode, "none")) {
        session$userData$rc_nav_moved <- TRUE
        updateQueryString(action$entry, mode = action$mode, session)
      }
    }, priority = 0, ignoreInit = TRUE)
    # Argument API
    check_url_for_basic_parameters(mode = "browser")
  })
}

check_url_for_basic_parameters <- function(mode = c("both", "browser", "observatory")) {
  mode_local <- match.arg(mode)
  if (mode_local == "observatory") return(invisible(NULL))
  with(rlang::caller_env(), {

  url_args <- isolate(getQueryString())
  if (length(url_args) > 0) {
    query <- url_args

    tag <- "dff"
    value <- query[tag][[1]]
    if (!is.null(value)) {
      print(paste("Update experiment from url API"))
      if (!(value %in% all_exp$name)) stop("You specified invalid experiment from URL API!")
      browser_options["default_experiment"] <- value
    }
    message("From URL:", browser_options["default_experiment"])

    tag <- "gene"
    value <- query[tag][[1]]
    if (!is.null(value)) {
      print(paste("Gene before:", browser_options["default_gene"]))
      print(paste("Update to:", value))
      browser_options["default_gene"] <- value
    }

    tag <- "tx"
    value <- query[tag][[1]]
    if (!is.null(value)){
      print(paste("Tx before:", browser_options["default_isoform"]))
      print(paste("Update to:", value))
      browser_options["default_isoform"] <- value
    }
    tag <- "library"
    value <- query[tag][[1]]
    if (!is.null(value)) {
      print(paste("Library update to:", value))
      browser_options["default_libs"] <- value
    }

    tag <- "go"
    value <- query[tag][[1]]
    if (!is.null(value)) {
      temp_value <- as.logical(value)
      if (!is.na(temp_value)) {
        browser_options["plot_on_start"] <- as.character(temp_value)
      }
    }

    tag <- "search"
    value <- query[tag][[1]]
    if (!is.null(value)) {
      temp_value <- as.character(value)
      if (!is.na(temp_value)) {
        browser_options["search_on_init"] <- as.character(value)
      }
    }

  }
  })
}

browser_specific_url_checker <- function(target = c("auto", "browser", "observatory")) {
  target_local <- match.arg(target)
  if (target_local == "observatory") return(invisible(NULL))
  with(rlang::caller_env(), {
    # url tags
    if (id == "browser") {
      url_args <- isolate(getQueryString())
      if (length(url_args) > 0) {
        query <- url_args
        print("Browser specific URL check")
        display_mode <- query[["display_mode"]]
        if (is.null(display_mode) && (!is.null(query[["frames_type"]]) || !is.null(query[["kmer"]]))) display_mode <- "manual"
        if (!is.null(display_mode) && display_mode %in% c("manual", "dynamic")) updateRadioButtons(session, "display_mode", selected = display_mode)
        for (tag in c("frames_type", "summary_track_type")) {
          value <- query[tag][[1]]
          if (!is.null(value)) {
            frame_type_update_select(value, tag)
          }
        }
        for (tag in c("colors")) {
          value <- query[tag][[1]]
          if (!is.null(value)) {
            updateSelectizeInput(inputId = tag, selected = value)
          }
        }

        tag <- "kmer"
        value <- query[tag][[1]]
        if (!is.null(value)) {
          kmer_update_select(value)
        }

        # Numeric box updates
        for (tag in c("extendLeaders", "extendTrailers", "collapsed_introns_width")) {
          value <- query[tag][[1]]
          if (!is.null(value)) {
            updateNumericInput(inputId = tag, value = value)
          }
        }
        # Free character box updated
        for (tag in c("customSequence", "genomic_region", "zoom_range", "y_range")) {
          value <- query[tag][[1]]
          if (!is.null(value)) {
            if (tag %in% c("genomic_region", "zoom_range")) value <-  gsub("p;", "+;", sub("p$", "+", value))
            updateTextInput(inputId = tag, value = as.character(value))
          }
        }

        # Checkbox updates
        for (tag in c("viewMode", "other_tx", "add_uorfs", "add_translon",
                      "add_translons_transcode", "summary_track",
                      "log_scale", "log_scale_protein","phyloP", "mapability", "exon_strip",
                      "collapsed_introns", "unique_align", "local_y_max", "explain_mode",
                      "mappability_shading", "dual_mappers")) {
          value <- query[tag][[1]]
          if (!is.null(value)) {
            updateCheckboxInput(inputId = tag, value = as.logical(value))
          }
        }
      }

      # User info is checked through browser
      kickoff <- reactiveVal(FALSE)
      fired <- reactiveVal(FALSE)
      observeEvent(list(input$gene, input$tx, input$library, input$y_range, input$local_y_max), {
                   if (!is.null(url_args$y_range) && !identical(input$y_range, url_args$y_range)) return()
                   if (!is.null(url_args$local_y_max) &&
                       !identical(input$local_y_max, as.logical(url_args$local_y_max))) return()
                   go_when_input_is_ready(
                     input, browser_options, fired, kickoff, libs,
                     runIDs(isolate(df()))
                   )},
                   ignoreInit = TRUE, ignoreNULL = TRUE)

      user_info <- reactive({
        is_cellphone <- rc_is_cellphone_ua(input$js_user_agent)
        list(
          userAgent = input$js_user_agent,
          is_cellphone = is_cellphone,
          width     = session$clientData$`output_browser-c_width`,
          height    = session$clientData$`output_browser-c_height`
        )
      })

      # Optional: print when something changes
      observe({
        cat("User info updated:\n")
        str(user_info())
      })
    }


  })
}

translon_specific_url_checker <- function() {
  with(rlang::caller_env(), {
    observeEvent(session$clientData$url_hash, { # PAGE: Predicted translons tables
      # Update experiment from url api
      page <- getPageFromURL(session)
      req(id == "predicted_translons" && page %in% c("predicted_translons", "Predicted Translons"))
      query <- getQueryString()
      req(length(query) > 0)

      tag <- "download_format"
      value <- query[tag][[1]]
      if (is.null(input[[tag]]) || !is.null(value) && value %in% c("xlsx", "csv")) {
        type <- ifelse(value == "xlsx", "excel", value)
        trigger_input <- paste0("trigger_download_", type)
        download_button <- paste0("download_", type)
        message("Downloading translon dataset!")
        download_trigger(type) # Defined outside
      }
      tag <- "dff"
      value <- query[tag][[1]]
      if (!is.null(value)) {
        print(paste("Update experiment from url API"))
        if (!(value %in% all_exp$name)) stop("You specified invalid experiment from URL API!")
        browser_options["default_experiment_translon"] <- value
      }

    }, priority = -150)
  })
}



libraries_string_split <- function(value, libs, run_ids = NULL) {
  value <- strsplit(x = value, ",", fixed = TRUE)[[1]]
  if (length(value) == 0 || anyNA(value)) return(libs[1])
  if (length(value) == 1 && value == "all") return(libs)

  if (!is.null(run_ids) && length(run_ids) != length(libs)) {
    stop("Library names and run IDs must have the same length!")
  }

  resolved <- lapply(value, function(identifier) {
    if (identifier %in% libs) return(identifier)
    if (!is.null(run_ids) && identifier %in% run_ids) {
      return(libs[run_ids == identifier])
    }
    character()
  })
  valid <- lengths(resolved) > 0
  if (!all(valid)) {
    warning(
      "Given libraries from URL are not part of this experiment: ",
      paste(value[!valid], collapse = ", ")
    )
  }

  selected <- unique(unlist(resolved[valid], use.names = FALSE))
  if (length(selected) == 0) return(libs[1])
  return(selected)
}

#' Browse a gene on Ribocrypt webpage
#'
#' Can also disply local RiboCrypt app if specified in the 'host' argument.
#' @inheritParams make_rc_url
#' @param browser getOption("browser")
#' @return browseURL, opens browse with page
#' @export
#' @examples
#' browseRC("ATF4", "ENSG00000128272")
#'
browseRC <- function(symbol = NULL, gene_id = NULL, tx_id = NULL,
                     exp = "all_merged-Homo_sapiens_modalities",
                     libraries = NULL, leader_extension = 0, trailer_extension = 0,
                     viewMode = FALSE, other_tx = FALSE,
                     plot_on_start = TRUE, frames_type = "columns", kmer=1,
                     add_translons = FALSE, add_translons_transcode = FALSE,
                     zoom_range = NULL,
                     genomic_region = NULL,
                     host = "https://ribocrypt.org",
                     browser = getOption("browser")) {

  full_url <- make_rc_url(symbol, gene_id, tx_id, exp, libraries,
                          leader_extension, trailer_extension,
                          viewMode, other_tx, plot_on_start, frames_type,
                          kmer, add_translons, add_translons_transcode,
                          zoom_range, genomic_region, host)
  browseURL(full_url, browser = browser)
}


#' Create URL to browse a gene on Ribocrypt webpage
#'
#' Can also make url for local RiboCrypt app'
#' On the actuall app, the function make_url_from_inputs is used on
#' the shiny reactive input object. This one is for manual use.
#' @inheritParams multiOmicsPlot_list
#' @param symbol gene symbol, default NULL
#' @param gene_id gene symbol, default NULL
#' @param tx_id gene symbol, default NULL
#' @param exp experiment name, default "all_merged-Homo_sapiens_modalities"
#' @param libraries NULL, default to first in experiment, c("RFP","RNA") would add RNA to default.
#' @param plot_on_start logical, default TRUE. Plot gene when opening browser.
#' @param frames_type "columns"
#' @param viewMode FALSE (transcript view), TRUE gives genomic.
#' @param other_tx FALSE, show all other annotation in region (isoforms etc.)
#' @param kmer integer, default 1 (no binning), binning size of windows, to smear out the signal.
#' @param add_translons logical, default FALSE. If TRUE, add translons predicted sequences in annotation,
#' if file exists.
#' @param add_translons_transcode logical, default FALSE. If TRUE, add transcode translons predicted sequences in annotation,
#' if file exists.
#' @param zoom_range character, zoom values.
#' @param genomic_region character, region to display
#' @param host url, default "https://ribocrypt.org". Set to localhost for local version.
#' @return character, URL.
#' @export
#' @examples
#' make_rc_url("ATF4", "ENSG00000128272")
make_rc_url <- function(symbol = NULL, gene_id = NULL, tx_id = NULL,
                        exp = "all_merged-Homo_sapiens_modalities",
                        libraries = NULL, leader_extension = 0, trailer_extension = 0,
                        viewMode = FALSE, other_tx = FALSE,
                        plot_on_start = TRUE, frames_type = "columns", kmer=1,
                        add_translons = FALSE, add_translons_transcode = FALSE,
                        zoom_range = NULL,
                        genomic_region = NULL,
                        host = "https://ribocrypt.org") {
  # TODO: Update to use input function above, to avoid writing twice
  if (any(is.null(symbol) & is.null(gene_id) & is.null(genomic_region)))
    stop("At least on of symbol, gene_id and genomic_region must be defined!")
  settings <- "/?"
  settings <- paste0(settings,
                    paste(paste("dff", exp, sep = "="),
                    paste("frames_type", frames_type, sep = "="),
                    paste("kmer", kmer, sep = "="),
                    paste("extendLeaders", leader_extension, sep = "="),
                    paste("extendTrailers", trailer_extension, sep = "="),
                    paste("viewMode", viewMode, sep = "="),
                    paste("other_tx", other_tx, sep = "="),
                    paste("add_translon", add_translons, sep = "="),
                    paste("add_translons_transcode", add_translons, sep = "="),
                    sep = "&"))
  if (!is.null(zoom_range)){
    zoom_range <- gsub("\\+;", "p;", sub("\\+$", "p", zoom_range))
    settings <- paste(settings, paste("zoom_range", zoom_range, sep = "="), sep = "&")
  }
  if (!is.null(genomic_region)){
    genomic_region <- gsub("\\+;", "p;", sub("\\+$", "p", genomic_region))
    settings <- paste(settings, paste("genomic_region", genomic_region, sep = "="), sep = "&")
  }

  prefix_url <- paste0(host, settings)
  if (!is.null(symbol)) {
    dt <- data.table(gene_id, symbol)
    dt[, merged_name := do.call(paste, .SD, ), .SDcols = c(2,1)]
    dt[, merged_name := sub(" ",  "-", merged_name, fixed = TRUE)]
    dt[, merged_name := sub("(^-)|(^NA-)",  "", merged_name, perl = TRUE)]
    gene <- dt$merged_name
  } else {
    gene <- gene_id
  }

  if (all(!is.null(tx_id))) tx_id <- paste0("&tx=", tx_id)
  if (all(!is.null(libraries))) libraries <- paste0("&library=", paste(libraries, collapse = ","))
  if (all(!is.null(gene))) gene_id <- paste0("&gene=", gene)
  select <- paste0(gene_id, tx_id, libraries)
  plot_on_start <- paste0("&go=", as.logical(plot_on_start))
  full_url <- paste0(prefix_url, select, plot_on_start)
  return(full_url)
}
