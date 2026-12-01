# Tutorial v2 (app v2 phase 2, PLAN_PHASE2.md section 8): inst/tutorial/tutorial_v2.md rendered with
# markdown::mark_html into the page (no iframe, no screenshots). One section per level plus
# "Share a view"; example links are relative state URLs (?level=..., the share-link format of
# app_share_link.R) so they work on any host.

#' Path of the tutorial markdown
#' @keywords internal
tutorial_v2_file <- function() system.file("tutorial", "tutorial_v2.md", package = "RiboCrypt")

#' Anchor id of a section heading ("Global / differential" -> "global-differential")
#' @keywords internal
tutorial_slug <- function(x) gsub("^-+|-+$", "", gsub("[^a-z0-9]+", "-", tolower(x)))

#' Tutorial sections of the markdown: heading, body text and links
#' @param path markdown file
#' @return data.table(section, id, words (body without link targets), links (list of URLs))
#' @keywords internal
tutorial_v2_sections <- function(path = tutorial_v2_file()) {
  lines <- readLines(path, warn = FALSE, encoding = "UTF-8")
  head <- grep("^## ", lines)
  ends <- c(head[-1] - 1L, length(lines))
  data.table::rbindlist(lapply(seq_along(head), function(i) {
    body <- paste(lines[(head[i] + 1L):ends[i]], collapse = "\n")
    links <- regmatches(body, gregexpr("\\]\\(([^)]+)\\)", body))[[1]]
    links <- sub("^\\]\\(", "", sub("\\)$", "", links))
    text <- gsub("\\]\\([^)]+\\)", "]", body)
    words <- length(strsplit(trimws(gsub("[^[:alnum:]' ]+", " ", text)), "\\s+")[[1]])
    title <- sub("^## ", "", lines[head[i]])
    data.table::data.table(section = title, id = tutorial_slug(title), words = words, links = list(links))
  }))
}

#' Tutorial HTML (fragment): markdown rendered, section ids added to the headings
#' @param path markdown file
#' @return character(1) HTML
#' @keywords internal
tutorial_v2_html <- function(path = tutorial_v2_file()) {
  html <- markdown::mark_html(file = path, template = FALSE)
  heads <- regmatches(html, gregexpr("<h2>[^<]*</h2>", html))[[1]]
  for (h in heads) {
    title <- sub("^<h2>(.*)</h2>$", "\\1", h)
    html <- sub(h, sprintf('<h2 id="%s">%s</h2>', tutorial_slug(title), title), html, fixed = TRUE)
  }
  html
}

#' Section of the tutorial for the old in-app help buttons (fakeClick anchors of the v1 tutorial)
#' @return named character, old anchor -> section id
#' @keywords internal
tutorial_help_anchors <- function() {
  c(exp = "select", lib = "select", metadata = "share-a-view", gene = "single-locus",
    linetype = "single-locus", settings = "single-locus", mbrowser = "single-locus",
    heatmap = "meta-loci", codonfilt = "global-differential", diffexp = "global-differential")
}

tutorial_ui <- function(id) {
  ns <- NS(id)
  tabPanel(title = "Tutorial", value = "tutorial", icon = icon("question"),
           tags$style(HTML(".rc-tutorial{max-width:820px;margin:0 auto 60px auto;font-size:15px;line-height:1.55}
.rc-tutorial h2{margin-top:1.6em;padding-top:.3em;border-top:1px solid #e5e5e5}
.rc-tutorial ul{padding-left:1.2em}.rc-tutorial li a{font-weight:500}")),
           div(class = "rc-tutorial", uiOutput(ns("tutorial"))))
}

tutorial_server <- function(id) {
  moduleServer(id, function(input, output, session) {
    output$tutorial <- renderUI(HTML(tutorial_v2_html()))
  })
}
