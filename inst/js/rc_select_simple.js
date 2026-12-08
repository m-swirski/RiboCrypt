// Simple Select page (R/observatory_selector_page.R, design 2026-12-08): the power-user controls are hidden until the
// "Advanced" toggle is pressed. Opening (1) marks the page (.rc-adv-open: groups card, sources, library table and
// the map tools show), (2) tells Shiny that the outputs inside became visible (the library table renders on first
// opening) and (3) lets the map re-measure. Links that carry a filter recipe open it at once.
(function () {
  if (window.rcSelectSimple) return;
  function opensAdvanced(hash, search) {
    return /explorer_recipe=/.test(String(hash || "")) || /[?&]select_advanced=1(&|$)/.test(String(search || ""));
  }
  function set(page, open) {
    page.classList.toggle("rc-adv-open", open);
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
      if (opensAdvanced(window.location.hash, window.location.search)) set(page, true);
    });
  }
  window.rcSelectSimple = { opensAdvanced: opensAdvanced, init: init, set: set };
  if (typeof document !== "undefined") {
    if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", init); else init();
    if (window.jQuery) jQuery(document).on("shiny:sessioninitialized", init);
  }
  if (typeof module !== "undefined" && module.exports) module.exports = { opensAdvanced: opensAdvanced };
})();
