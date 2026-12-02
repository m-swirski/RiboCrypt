// Single-choice selectize boxes (gene, species, transcript, ...): typing REPLACES the current value (Håkon 2026-12-02).
// Selectize blocks typing while its one item is selected (onKeyDown: isFull() -> preventDefault), so the user had to
// press Backspace first. A capture-phase listener runs before selectize's own handler: on the first typed character
// it clears the item silently (Shiny is not told; the old value stays the input value) and shows the old label as the
// placeholder, so the character starts a new search. Leaving the box (blur) or Esc without a choice restores the old
// value silently; choosing an option sends it to Shiny as usual. Multi-selects, locked/disabled boxes and boxes inside
// an element with class "rc-no-type-replace" are left alone. updateSelectizeInput (also server = TRUE) is untouched:
// a value set by the server while the box is cleared wins (nothing is restored over it).
(function () {
  var KEY = '_rcTypeReplace';

  // selectize instance of a control input (<select class="selectized"> precedes its .selectize-control wrapper)
  function instanceOf(target) {
    if (!target || !target.closest) return null;
    var ctl = target.closest('.selectize-control');
    if (!ctl || ctl.closest('.rc-no-type-replace')) return null;
    var el = ctl.previousElementSibling;
    if (!(el && el.selectize) && ctl.parentNode) el = ctl.parentNode.querySelector('.selectized');
    var inst = el && el.selectize;
    if (!inst || !inst.$control_input || inst.$control_input[0] !== target) return null;
    return inst;
  }

  function isSingle(inst) {
    return !!inst && inst.settings && inst.settings.mode !== 'multi' && inst.settings.maxItems === 1;
  }

  // Does this key event type a character into the box? (phones: virtual keyboards send key "Unidentified" / 229)
  function typesCharacter(e) {
    if (!e || e.ctrlKey || e.metaKey || e.altKey) return false;
    if (e.keyCode === 229 || e.key === 'Unidentified' || e.key === 'Process') return true;
    return typeof e.key === 'string' && e.key.length === 1;
  }

  // Clear the selected item silently and remember it (no-op unless a single box holds a value)
  function begin(inst) {
    if (!isSingle(inst) || inst.isLocked || inst.isDisabled || !inst.items || !inst.items.length) return false;
    var value = inst.items[0];
    var option = inst.options ? inst.options[value] : null;
    var field = inst.settings.labelField || 'label';
    var label = option && option[field] != null ? String(option[field]) : String(value);
    if (!inst[KEY]) inst[KEY] = {placeholder: inst.settings.placeholder};
    inst[KEY].value = value;
    inst[KEY].option = option;
    if (!inst[KEY].hooked && typeof inst.on === 'function') {
      inst[KEY].hooked = true;
      // in the browser the restore runs after the current selectize operation: a server update
      // (updateSelectizeInput) that detaches the control input fires blur INSIDE addItem(); restoring there nests
      // setValue() in addItems() and throws in insertBefore. After the timeout a value set by the server wins.
      inst.on('blur', function () {
        if (typeof window !== 'undefined' && typeof window.setTimeout === 'function') window.setTimeout(function () { end(inst); }, 0);
        else end(inst);
      });
    }
    inst.settings.placeholder = label;
    inst.clear(true);  // silent: the bound <select> fires no change, Shiny keeps the old value
    return true;
  }

  // Restore the remembered value when nothing was chosen; always restore the placeholder setting
  function end(inst) {
    var s = inst && inst[KEY];
    if (!s || s.value === undefined) return false;
    // forget the value first: setValue() moves the control input out of the DOM for a moment, which blurs it and
    // would run end() again inside selectize's addItems() (nested addItems throws in insertBefore)
    var value = s.value, option = s.option, restored = false;
    s.value = undefined;
    s.option = undefined;
    if (!inst.items.length) {
      if (option && inst.options && !inst.options[value] && typeof inst.addOption === 'function') inst.addOption(option);
      if (typeof inst.setTextboxValue === 'function') inst.setTextboxValue('');
      inst.setValue(value, true);
      restored = true;
    }
    inst.settings.placeholder = s.placeholder;
    if (inst.$control_input && inst.items.length) inst.$control_input.removeAttr('placeholder');
    if (typeof inst.updatePlaceholder === 'function') inst.updatePlaceholder();
    return restored;
  }

  if (typeof module !== 'undefined' && module.exports) {
    module.exports = {instanceOf: instanceOf, isSingle: isSingle, typesCharacter: typesCharacter, begin: begin, end: end};
    return;
  }

  document.addEventListener('keydown', function (e) {
    var inst = instanceOf(e.target);
    if (!inst) return;
    if (e.key === 'Escape' && inst[KEY] && inst[KEY].value !== undefined && !(inst.$control_input.val() || '').length) {
      end(inst);
      return;
    }
    if (typesCharacter(e)) begin(inst);
  }, true);
  // A server update (updateSelectizeInput, e.g. a module that initialises its gene box on the first visit of its tab)
  // that lands while the user is typing wipes the typed query. Keep it: for up to 4 s after the update, while the box
  // keeps focus and its text is empty, put the query back and search again (the server's new value becomes the one a
  // blur restores). Stops as soon as the user changes the text.
  function keepQuery(inst, q) {
    var ci = inst.$control_input && inst.$control_input[0];
    if (!ci) return;
    var t0 = Date.now();
    (function tick() {
      if (Date.now() - t0 > 4000) return;
      if (document.activeElement !== ci && !inst.isFocused) return;
      var v = ci.value || '';
      if (v === '') {
        begin(inst);
        if (typeof inst.setTextboxValue === 'function') inst.setTextboxValue(q);
        if (typeof inst.onSearchChange === 'function') inst.onSearchChange(q);
        if (typeof inst.refreshOptions === 'function') inst.refreshOptions(true);
      } else if (v !== q) return;
      window.setTimeout(tick, 150);
    })();
  }
  if (window.jQuery) window.jQuery(document).on('shiny:updateinput', function (e) {
    var el = e.target, inst = el && el.selectize;
    if (!isSingle(inst) || !inst.$control_input) return;
    if (document.activeElement !== inst.$control_input[0] && !inst.isFocused) return;
    var q = inst.$control_input.val() || '';
    if (q.length) keepQuery(inst, q);
  });
  // phones whose keyboards send no usable keydown: the first inserted text also starts a new search
  document.addEventListener('beforeinput', function (e) {
    if (!e.inputType || e.inputType.indexOf('insert') !== 0) return;
    var inst = instanceOf(e.target);
    if (inst) begin(inst);
  }, true);
}());
