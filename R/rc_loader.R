# Ribosome loading animation (Håkon 2026-12-17: ribosomes instead of the moving dots; he chose the circular polysome).
#
# rc_spinner() replaces shinycssloaders::withSpinner() at every call site: it keeps shinycssloaders'
# show / hide logic (the .load-container sibling it toggles while the output recalculates) and swaps
# only the CSS loader element for an inline SVG: a circular polysome (closed-loop mRNA with five
# ribosomes moving clockwise, nascent chains longer downstream). Pure CSS + inline SVG, no image assets,
# no ids (many spinners per page), transform animation only, static under prefers-reduced-motion.
# options(RiboCrypt.loader = "dots") gives the old shinycssloaders spinner with the call site's own
# type / colour / size.

#' Loader chosen for this app: options(RiboCrypt.loader), default "polysome"
#' @param loader character or NULL
#' @return character(1), "polysome" or "dots" (the old shinycssloaders spinner)
#' @keywords internal
rc_loader_choice <- function(loader = getOption("RiboCrypt.loader", "polysome")) {
  if (is.null(loader) || !length(loader) || is.na(loader[1])) return("polysome")
  if (identical(as.character(loader[1]), "dots")) "dots" else "polysome"
}

# One 80S ribosome in local coordinates: mRNA along y = 0, large subunit above, small subunit below,
# the exit tunnel at the top of the large subunit.
rc_loader_ribosome_svg <- function(x, y, scale = 1) {
  sprintf(paste0('<g transform="translate(%s %s) scale(%s)">',
    '<path class="rc-ldr-ssu" d="M-11 2.4C-12 8.6-5 12 0 12C5 12 12 8.6 11 2.4C6 3.7-6 3.7-11 2.4Z"/>',
    '<path class="rc-ldr-lsu" d="M-14-2.4C-15.6-12-8.4-19.5 0-19.5C8.8-19.5 15.6-12 14-2.4C9-1.1-9-1.1-14-2.4Z"/>',
    '<path class="rc-ldr-shine" d="M-8.5-13.5C-6.5-16.2-3.5-17.2-0.5-17.2"/></g>'), x, y, scale)
}

#' SVG of the loader: circular polysome
#' @return character(1), an <svg> element (aria-hidden; the text label is added by rc_loader())
#' @keywords internal
rc_loader_svg <- function() {
  s <- 0.66; r <- 28  # ribosome scale and mRNA ring radius (viewBox 120 x 120, centre 60 60)
  ribs <- vapply(0:4, function(k) {
    # chain from the exit tunnel outwards, leaning back (translation is clockwise); downstream = longer
    n <- k + 1L
    x0 <- 60 + 3 * s; y0 <- 60 - r - 21 * s
    beads <- vapply(seq_len(n) - 1L, function(i) sprintf('<circle class="rc-ldr-bead" cx="%s" cy="%s" r="1.6"/>',
      round(x0 - 1.4 * i, 2), round(y0 - 2.6 * i, 2)), character(1))
    sprintf('<g transform="rotate(%s 60 60)">%s%s</g>', k * 72, paste(beads, collapse = ""),
            rc_loader_ribosome_svg(60, 60 - r, s))
  }, character(1))
  paste0('<svg class="rc-ldr-svg" viewBox="0 0 120 120" aria-hidden="true" focusable="false" ',
         'xmlns="http://www.w3.org/2000/svg">',
         sprintf('<circle class="rc-ldr-mrna" cx="60" cy="60" r="%s" fill="none"/>', r),
         sprintf('<circle class="rc-ldr-ring-ticks" cx="60" cy="60" r="%s" fill="none"/>', r),
         '<g class="rc-ldr-ring">', paste(ribs, collapse = ""), '</g></svg>')
}

#' CSS of the loader (once per page)
#' @return a singleton head style tag
#' @keywords internal
rc_loader_css <- function() {
  htmltools::singleton(tags$head(tags$style(id = "rc-loader-css", HTML(rc_loader_css_text()))))
}

#' @rdname rc_loader_css
#' @keywords internal
rc_loader_css_text <- function() {
  "
.rc-ldr { --ldr-lsu:#218477; --ldr-ssu:#74c2b4; --ldr-shine:rgba(255,255,255,.38); --ldr-mrna:#8a9ea0;
  --ldr-chain:#e0962f; --rc-ldr-scale:1;
  display:inline-flex; flex-direction:column; align-items:center; gap:6px; line-height:1; }
[data-bs-theme='dark'] .rc-ldr, .rc-ldr-on-dark .rc-ldr { --ldr-lsu:#3cb8a5; --ldr-ssu:#a6ded3;
  --ldr-shine:rgba(255,255,255,.28); --ldr-mrna:#9fb4b6; --ldr-chain:#f3b764; }
.rc-ldr-svg { display:block; overflow:hidden; width:calc(var(--rc-ldr-scale) * 80px); height:auto; }
.rc-ldr-page { --rc-ldr-scale:2; }
.rc-ldr-caption { font-size:.9rem; color:var(--rc-muted,#74888a); }
.rc-ldr-label { position:absolute !important; width:1px; height:1px; overflow:hidden; clip:rect(0 0 0 0);
  white-space:nowrap; }
.rc-ldr-lsu { fill:var(--ldr-lsu); }
.rc-ldr-ssu { fill:var(--ldr-ssu); }
.rc-ldr-shine { fill:none; stroke:var(--ldr-shine); stroke-width:1.6; stroke-linecap:round; }
.rc-ldr-mrna { stroke:var(--ldr-mrna); stroke-width:1.8; }
.rc-ldr-ring-ticks { stroke:var(--ldr-mrna); stroke-width:4.4; stroke-dasharray:1.1 4.76; }
.rc-ldr-bead { fill:var(--ldr-chain); }
.rc-ldr-ring { transform-box:view-box; transform-origin:60px 60px; animation:rc-ldr-spin 6s linear infinite; }
@keyframes rc-ldr-spin { from { transform:rotate(0deg); } to { transform:rotate(360deg); } }
@media (prefers-reduced-motion: reduce) {
  .rc-ldr *, .rc-ldr *::before, .rc-ldr *::after { animation:none !important; }
}
/* in a shinycssloaders container (rc_spinner()): centred like the old spinner */
.load-container.rc-ldr-container { text-align:center; }
.load-container.rc-ldr-container .rc-ldr { margin:1.2em auto; }
"
}

#' The ribosome loader element
#' @param size numeric scale (1 = inline plot spinner, 80 px)
#' @param page logical, full-page size (scale 2) with a visible caption
#' @param label character, text for screen readers (and the caption on a page loader)
#' @return tag (span.rc-ldr, role status) with the loader CSS attached
#' @keywords internal
rc_loader <- function(size = 1, page = FALSE, label = "Loading...") {
  size <- suppressWarnings(as.numeric(size))
  if (!length(size) || is.na(size[1]) || size[1] <= 0) size <- 1
  # shinycssloaders sizes 0.5-0.6 were small tiles; below 75 % the ribosomes are unreadable
  scale <- max(0.75, min(3, size[1]))
  tagList(rc_loader_css(),
    tags$span(class = paste("rc-ldr rc-ldr-polysome", if (page) "rc-ldr-page"),
              role = "status", `data-rc-loader` = "polysome",
              style = if (!page && scale != 1) sprintf("--rc-ldr-scale:%s", scale),
              HTML(rc_loader_svg()),
              if (page) tags$span(class = "rc-ldr-caption", label) else tags$span(class = "rc-ldr-label", label)))
}

#' Output spinner of the app: shinycssloaders::withSpinner() with the ribosome loader
#'
#' Drop-in for shinycssloaders::withSpinner(): same arguments (type, color, size, proxy.height, ...).
#' The loader element is replaced by rc_loader(); `type` / `color` are ignored (app palette), `size`
#' scales it. options(RiboCrypt.loader = "dots") returns the old spinner unchanged.
#' @param ui_element a Shiny output tag
#' @param ... passed to shinycssloaders::withSpinner()
#' @param loader "polysome" or "dots"
#' @return tag
#' @keywords internal
rc_spinner <- function(ui_element, ..., loader = rc_loader_choice()) {
  if (identical(rc_loader_choice(loader), "dots")) return(shinycssloaders::withSpinner(ui_element, ...))
  args <- list(...)
  args$custom.css <- TRUE  # no per-id CSS for the old loader types
  args$image <- NULL
  sp <- do.call(shinycssloaders::withSpinner, c(list(ui_element), args))
  deps <- htmltools::htmlDependencies(sp)
  q <- htmltools::tagQuery(sp)
  q$children(".load-container")$removeClass(paste0("load", 0:8))$addClass("rc-ldr-container")
  q$resetSelected()$children(".load-container")$children(".loader")$replaceWith(rc_loader(size = args$size %||% 1))
  htmltools::attachDependencies(q$allTags(), deps)
}
