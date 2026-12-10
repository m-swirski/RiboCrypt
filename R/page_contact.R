# Contact page (top-level tab right of the Tutorial): who made RiboCrypt, where to send feedback, how to join
# the community and where the source code is. Static HTML in the page (no server part, shows at once); the
# styling follows the Home page cards (inst/home/home.css) but is self-contained, because the Home assets are
# only loaded when the Home page is enabled. The context bar, the back-link and the first-visit strip are hidden
# on this tab, as the bar is on Home (body[data-rc-tab='contact'] rules next to the Home ones).
# TODO: add a "Cite RiboCrypt" line when the paper is out.

#' Links of the Contact page
#' @return named character vector: feedback (Google Form), github, issues, bioconductor
#' @keywords internal
rc_contact_links <- function() {
  c(feedback = "https://forms.gle/PXcLZGMdJtCqWdvQ9",
    github = "https://github.com/m-swirski/RiboCrypt",
    issues = "https://github.com/m-swirski/RiboCrypt/issues",
    bioconductor = "https://bioconductor.org/packages/RiboCrypt")
}

#' Contact address of the Community card (the package maintainer address of DESCRIPTION)
#' @return character(1)
#' @keywords internal
rc_contact_email <- function() "michal.swirski@uw.edu.pl"

#' CSS of the Contact page
#' @noRd
rc_contact_css <- function() {
  ".rc-contact{max-width:980px;margin:0 auto 60px auto;padding:0 4px;color:#243b3a}
.rc-contact-eyebrow{font-size:12px;letter-spacing:.14em;font-weight:600;color:#218477;margin-top:14px}
.rc-contact h1{font-family:Georgia,serif;font-weight:400;font-size:36px;margin:8px 0}
.rc-contact-lead{color:#5f7375;font-size:16px;max-width:720px;margin-bottom:22px}
.rc-contact-grid{display:grid;grid-template-columns:repeat(2,minmax(0,1fr));gap:18px}
.rc-contact-card{background:#fff;border:1px solid #e2ebe8;border-radius:16px;padding:20px}
.rc-contact-card h3{margin:0 0 8px;font-size:19px}
.rc-contact-card p{margin:0 0 10px;font-size:15px;line-height:1.55}.rc-contact-card p:last-child{margin-bottom:0}
.rc-contact-muted{color:#6b7f7d;font-size:13.5px !important}
.rc-contact-links{list-style:none;padding:0;margin:0;font-size:15px;line-height:1.9}
.rc-contact .btn{margin-top:4px}
@media (max-width: 767px){.rc-contact-grid{grid-template-columns:1fr}.rc-contact h1{font-size:28px}
  .rc-contact .btn{display:block;width:100%}}"
}

#' Contact page
#'
#' Creators and affiliations, the feedback form, the community (Discord, on request by e-mail) and the source code.
#' External links open in a new tab.
#' @param id character(1), module id (the page has no inputs; kept for the page signature)
#' @return shiny tabPanel, value "contact"
#' @keywords internal
contact_ui <- function(id = "contact") {
  ns <- NS(id)
  links <- rc_contact_links()
  ext <- function(href, ...) tags$a(href = href, target = "_blank", rel = "noopener", ...)
  card <- function(title, ...) div(class = "rc-contact-card", h3(title), ...)
  tabPanel(title = "Contact", value = "contact", icon = icon("envelope"),
    tags$style(HTML(rc_contact_css())),
    div(class = "rc-contact", id = ns("contact"),
      div(class = "rc-contact-eyebrow", "CONTACT"),
      h1("Get in touch"),
      p(class = "rc-contact-lead",
        "RiboCrypt is an open-source project. Questions, bug reports and ideas are welcome."),
      div(class = "rc-contact-grid",
        card("Who we are",
          p("RiboCrypt was created by Micha\u0142 \u015awirski and H\u00e5kon Tjeldnes, and is developed at the ",
            "University of Oslo and the University of Warsaw.")),
        card("Feedback",
          p("Found a problem, miss a feature or a dataset? Tell us in a short form."),
          ext(links[["feedback"]], class = "btn btn-primary", role = "button", id = ns("feedback"),
              icon("comment-dots"), " Give feedback"),
          p(class = "rc-contact-muted", style = "margin-top:10px", "Opens a Google Form in a new tab.")),
        card("Community",
          p("We have a Discord server for users and contributors."),
          p("Access is granted on request: contact ",
            tags$a(href = paste0("mailto:", rc_contact_email()), "Micha\u0142 \u015awirski", .noWS = "after"), ".")),
        card("Code",
          tags$ul(class = "rc-contact-links",
            tags$li(icon("github"), " ", ext(links[["github"]], "Source code on GitHub")),
            tags$li(icon("bug"), " ", ext(links[["issues"]], "Report a bug as a GitHub issue")),
            tags$li(icon("cube"), " ", ext(links[["bioconductor"]], "R package on Bioconductor")))))))
}
