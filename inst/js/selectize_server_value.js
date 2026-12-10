// Server-side selectize updates (updateSelectizeInput(server = TRUE), e.g. the gene box of 60k genes): show the new
// value at once. Shiny's binding clears the box and sets the value only after an HTTP request for the choices
// returns, and that request waits for every observer running in the R process (a species switch: seconds, while
// hidden pages load the new species). Right after Shiny's update this script puts the value back as a provisional
// option (label = value) and selects it, so the box shows it and Shiny gets it immediately; when the choices arrive
// the provisional option takes the server's label. Same final value and options as before. Skipped while the user
// types in the box (focused) and for multi-selects. (t1210-rc-speed-r3)
(function () {
  function isSingle(inst) {
    return !!inst && inst.settings && inst.settings.mode !== 'multi' && inst.settings.maxItems === 1;
  }

  // after Shiny's receiveMessage cleared the box: select the provisional option (returns true if it did)
  function provisional(inst, value) {
    if (!isSingle(inst) || value === undefined || value === null || value === '' || Array.isArray(value)) return false;
    if (inst.isFocused || (inst.items && inst.items.length)) return false;
    var s = inst.settings, vf = s.valueField || 'value', lf = s.labelField || 'label';
    value = String(value);
    if (!inst.options[value]) {
      var opt = {}; opt[vf] = value; opt[lf] = value; opt._rcProvisional = true;
      inst.addOption(opt);
    }
    inst.setValue(value);
    inst._rcProvisionalPending = value;
    if (!inst._rcProvisionalHooked && typeof inst.on === 'function') {
      inst._rcProvisionalHooked = true;
      // the server's choices: give provisional options their real label (addOption ignores existing values).
      // Shiny's first answer always contains a valid selected value; if it does not, the value was not a choice:
      // drop it, as Shiny's binding would never have selected it.
      inst.on('load', function (data) {
        var pending = inst._rcProvisionalPending, found = false;
        inst._rcProvisionalPending = undefined;
        (data || []).forEach(function (o) {
          var v = o && o[vf]; if (v === undefined || v === null) return;
          if (String(v) === pending) found = true;
          var cur = inst.options[String(v)];
          if (cur && cur._rcProvisional) inst.updateOption(String(v), o);
        });
        if (pending !== undefined && !found) {
          var cur = inst.options[pending];
          if (cur && cur._rcProvisional) {
            if (inst.items && inst.items.indexOf(pending) >= 0) inst.clear();
            inst.removeOption(pending);
          }
        }
      });
    }
    return true;
  }

  // Only the gene boxes (ids "gene" / "<module>-gene"): an early value in other server-side selects changes the
  // order in which their pages see inputs (Select share links of other species fell back to human: experiment
  // select "observatory-selector-dff", go-live check 2026-12-10).
  function eligible(el) { return !!el && typeof el.id === 'string' && /(^|-)gene$/.test(el.id); }

  if (typeof module !== 'undefined' && module.exports) {
    module.exports = {isSingle: isSingle, provisional: provisional, eligible: eligible};
    return;
  }

  if (window.jQuery) window.jQuery(document).on('shiny:updateinput', function (e) {
    var m = e.message, el = e.target;
    if (!m || m.url === undefined || m.value === undefined || !eligible(el)) return;
    // Shiny's binding runs after this event (clear(), then the ajax load): act right after it
    window.setTimeout(function () { provisional(el.selectize, m.value); }, 0);
  });
}());
