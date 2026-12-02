// Plotly outputs with class "rc-plotly-react" (gene card plots, speed pass t1202-76): a new value for a plot that is
// already drawn is applied with Plotly.react (~25-30 ms per plot) instead of the plotly htmlwidget's purge + newPlot
// (~50-70 ms). Same figure state (data, layout, config; checked against a fresh newPlot). Event handlers bound at
// the first draw stay attached (react keeps the graph div). The first draw, values with JS evals or render hooks,
// and every other plotly output use the widget's own renderValue.
(function () {
  function patch() {
    if (!window.Shiny || !Shiny.outputBindings || !Shiny.outputBindings.getBindings) return false;
    var list = Shiny.outputBindings.getBindings(), entry = null;
    for (var i = 0; i < list.length; i++) if ((list[i].name || (list[i].binding && list[i].binding.name)) === "plotly") entry = list[i];
    if (!entry || !entry.binding) return false;
    var b = entry.binding;
    if (b.__rcReact) return true;
    var orig = b.renderValue;
    b.renderValue = function (el, data) {
      var inst = el.htmlwidget_data_init_result;
      var x = data && data.x;
      var evals = data && data.evals, hooks = data && data.jsHooks;
      if (el.classList && el.classList.contains("rc-plotly-react") && inst && inst.plotly && el._fullLayout && x && x.data &&
          !(evals && evals.length) && !(hooks && hooks.render && hooks.render.length) && !(x.layout && x.layout.transition) &&
          window.Plotly && Plotly.react) {
        Shiny.renderDependencies(data.deps);
        var lay = x.layout || {};
        inst.width = lay.width; inst.height = lay.height; inst.autosize = lay.autosize || true;
        if (window.crosstalk) crosstalk.var("plotlyCrosstalkOpts").set(x.highlight);
        window.PLOTLYENV = window.PLOTLYENV || {}; window.PLOTLYENV.BASE_URL = x.base_url;
        el.style.visibility = "inherit";
        return Plotly.react(el, x.data, x.layout, x.config);
      }
      return orig.call(this, el, data);
    };
    // a resize to the size the plot already has (tab shown after the card was drawn at its width) is skipped
    var origResize = b.resize;
    if (origResize) b.resize = function (el, width, height) {
      var inst = el.htmlwidget_data_init_result, fl = el._fullLayout;
      if (el.classList && el.classList.contains("rc-plotly-react") && inst && inst.autosize && fl) {
        var w = inst.width || width, h = inst.height || height;
        if (Math.round(fl.width) === Math.round(w) && Math.round(fl.height) === Math.round(h)) return;
      }
      return origResize.apply(this, arguments);
    };
    b.__rcReact = true;
    return true;
  }
  if (!patch() && window.jQuery) jQuery(document).one("shiny:connected", patch);
})();
