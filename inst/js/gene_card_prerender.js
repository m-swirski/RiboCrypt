// Gene card tab (speed pass t1202-76): until the card has been drawn once, its tab pane is laid out with zero height
// and visibility:hidden instead of display:none, so the plots built in idle time (module prewarm) are drawn at the
// width they have when the tab is shown (no relayout on the first click) and Shiny treats the outputs as visible.
// After both plots are drawn (or the tab is shown) the pane is an ordinary hidden tab pane again.
(function () {
  var NS = "gene_card";
  function pane() { var t = document.getElementById(NS + "-title"); return t && t.closest ? t.closest(".tab-pane") : null; }
  function drawn(id) { var g = document.getElementById(NS + "-" + id); return !!(g && g._fullLayout); }
  function finish(p) {
    if (!p || !p.classList.contains("rc-prerender")) return;
    p.classList.remove("rc-prerender");
    if (window.jQuery) jQuery(p).trigger("hidden");  // Shiny re-reads the hidden state of the outputs
  }
  function start() {
    var p = pane();
    if (!p || p.classList.contains("active")) return;
    p.classList.add("rc-prerender");
    if (!window.jQuery) return;
    var check = function () { if (drawn("expression") && drawn("ratio")) { jQuery(document).off("plotly_afterplot.rcPrerender"); setTimeout(function () { finish(p); }, 0); } };
    jQuery(document).on("plotly_afterplot.rcPrerender", ".js-plotly-plot", check);
    jQuery(document).on("shown.bs.tab.rcPrerender", function () { if (p.classList.contains("active")) { jQuery(document).off(".rcPrerender"); finish(p); } });
  }
  if (document.readyState === "loading") document.addEventListener("DOMContentLoaded", start); else start();
})();
