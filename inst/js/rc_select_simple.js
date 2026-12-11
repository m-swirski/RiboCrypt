// Simple Select page (R/observatory_selector_page.R, design 2026-12-08): the power-user controls are hidden until the
// "Advanced" toggle is pressed. Opening (1) marks the page (.rc-adv-open: groups card, sources, library table and
// the map tools show), (2) tells Shiny that the outputs inside became visible (the library table renders on first
// opening) and (3) lets the map re-measure. Links that carry a filter recipe open it at once.
// Advanced layout (2026-12-10): the group sources are the "Make groups" dropdown (<details class="rc-select-adv-builder">,
// R/selection_panel.R rc_selection_builder_dropdown()); it closes on Escape, its close button, a click outside and when
// Advanced closes. Recipe links open it too (their filter lives there).
(function () {
  if (window.rcSelectSimple) return;
  function opensAdvanced(hash, search) {
    return /explorer_recipe=/.test(String(hash || "")) || /[?&]select_advanced=1(&|$)/.test(String(search || ""));
  }
  function builderOf(page) { return page.querySelector("details.rc-select-adv-builder"); }
  function setBuilder(page, open) {
    var d = builderOf(page);
    if (d && d.open !== open) d.open = open;  // the "toggle" event does the rest
  }
  // Advanced (Håkon 2026-12-11): the simple card (Compare parts hidden by CSS; restore notice, "Open in Single locus",
  // "Other views" left) moves into the Groups card, back on "Back to basic". Moving keeps the Shiny bindings.
  function placeSimple(page, open) {
    var card = page.querySelector(".rc-simple");
    var slot = page.querySelector(".rc-select-adv-open-slot");
    var home = page.querySelector(".rc-select-simple-home");
    if (!card || !slot || !home) return;
    var target = open ? slot : home;
    if (card.parentNode !== target) target.appendChild(card);
  }
  function set(page, open) {
    page.classList.toggle("rc-adv-open", open);
    placeSimple(page, open);
    if (!open) setBuilder(page, false);
    var b = page.querySelector(".rc-select-more-toggle");
    if (b) b.setAttribute("aria-expanded", open ? "true" : "false");
    if (window.jQuery) jQuery(page).find(".rc-select-adv-only").trigger(open ? "shown" : "hidden");
    try { window.dispatchEvent(new Event("resize")); } catch (e) { /* old browsers */ }
  }
  function init() {
    document.querySelectorAll(".rc-select-page").forEach(function (page) {
      if (page.dataset.rcBound) return;
      page.dataset.rcBound = "1";
      var b = page.querySelector(".rc-select-more-toggle");
      if (b) b.addEventListener("click", function () { set(page, !page.classList.contains("rc-adv-open")); });
      var d = builderOf(page);
      if (d) {
        d.addEventListener("toggle", function () {
          var s = d.querySelector("summary");
          if (s) s.setAttribute("aria-expanded", d.open ? "true" : "false");
          if (window.jQuery) jQuery(d).find(".rc-select-adv-builder-menu").trigger(d.open ? "shown" : "hidden");
        });
        var c = d.querySelector(".rc-select-adv-builder-close");
        if (c) c.addEventListener("click", function () { d.open = false; });
        document.addEventListener("mousedown", function (ev) {
          var t = ev.target;
          // selectize menus, modals and notifications are outside the menu but belong to its work
          if (!d.open || !t || !t.closest || d.contains(t) || t.closest(".selectize-dropdown, .modal, #shiny-notification-panel")) return;
          d.open = false;
        });
        document.addEventListener("keydown", function (ev) {
          if (d.open && ev.key === "Escape") { d.open = false; var s = d.querySelector("summary"); if (s) s.focus(); }
        });
      }
      if (opensAdvanced(window.location.hash, window.location.search)) {
        set(page, true);
        if (/explorer_recipe=/.test(String(window.location.hash || ""))) setBuilder(page, true);
      }
    });
  }
  window.rcSelectSimple = { opensAdvanced: opensAdvanced, init: init, set: set, setBuilder: setBuilder, placeSimple: placeSimple };
  if (typeof document !== "undefined") {
    if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init); else init();
    if (window.jQuery) jQuery(document).on("shiny:sessioninitialized", init);
  }
  if (typeof module !== "undefined" && module.exports) module.exports = { opensAdvanced: opensAdvanced };
})();
