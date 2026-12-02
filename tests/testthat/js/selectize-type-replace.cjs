// selectize_type_replace.js: typing replaces the value of single selectize boxes; leaving restores it.
const test = require('node:test');
const assert = require('node:assert');
const api = require(process.env.RIBOCRYPT_TYPE_REPLACE_JS);

// minimal selectize instance: items, options, settings, clear / setValue / addOption, 'blur' handlers
function fakeSelectize({ mode = 'single', maxItems = 1, value = 'ATF4-ENSG1', placeholder } = {}) {
  const attrs = {};
  const inst = {
    settings: { mode, maxItems, labelField: 'label', placeholder },
    options: { 'ATF4-ENSG1': { value: 'ATF4-ENSG1', label: 'ATF4' }, 'HBB-ENSG2': { value: 'HBB-ENSG2', label: 'HBB' } },
    items: value ? [value] : [], silentFlags: [], handlers: {}, text: '',
    $control_input: { val: () => inst.text, attr: (k, v) => { if (v === undefined) return attrs[k]; attrs[k] = v; },
                      removeAttr: (k) => { delete attrs[k]; } },
    attrs,
    on(ev, fn) { (this.handlers[ev] = this.handlers[ev] || []).push(fn); },
    fire(ev) { (this.handlers[ev] || []).forEach((f) => f()); },
    clear(silent) { this.items = []; this.silentFlags.push(['clear', silent]); this.updatePlaceholder(); },
    setValue(v, silent) { this.silentFlags.push(['setValue', silent]); this.fire('blur');  // selectize blurs while adding
      if (this.options[v]) this.items = [v]; },
    addOption(o) { this.options[o.value] = o; },
    setTextboxValue(t) { this.text = t; },
    updatePlaceholder() { if (!this.settings.placeholder) return; if (this.items.length) delete attrs.placeholder; else attrs.placeholder = this.settings.placeholder; },
  };
  return inst;
}

test('typesCharacter: printable keys and phone keyboards, not navigation or shortcuts', () => {
  assert.strictEqual(api.typesCharacter({ key: 'h' }), true);
  assert.strictEqual(api.typesCharacter({ key: '1' }), true);
  assert.strictEqual(api.typesCharacter({ key: 'Unidentified', keyCode: 229 }), true);
  for (const key of ['ArrowDown', 'Enter', 'Tab', 'Escape', 'Shift', 'Backspace']) assert.strictEqual(api.typesCharacter({ key }), false, key);
  assert.strictEqual(api.typesCharacter({ key: 'c', ctrlKey: true }), false);
  assert.strictEqual(api.typesCharacter({ key: 'v', metaKey: true }), false);
});

test('begin clears the item silently and shows the old label; blur without a choice restores it silently', () => {
  const s = fakeSelectize({ placeholder: 'Type a gene' });
  assert.strictEqual(api.begin(s), true);
  assert.deepStrictEqual(s.items, []);
  assert.deepStrictEqual(s.silentFlags[0], ['clear', true]);
  assert.strictEqual(s.attrs.placeholder, 'ATF4');
  s.text = 'zz';
  s.fire('blur');
  assert.deepStrictEqual(s.items, ['ATF4-ENSG1']);
  assert.deepStrictEqual(s.silentFlags[1], ['setValue', true]);
  assert.strictEqual(s.silentFlags.length, 2, 'no nested restore from the blur inside setValue');
  assert.strictEqual(s.settings.placeholder, 'Type a gene');
  assert.strictEqual(s.attrs.placeholder, undefined);
  assert.strictEqual(s.text, '');
});

test('a chosen option (or a server update) wins: nothing is restored over it', () => {
  const s = fakeSelectize();
  api.begin(s);
  s.items = ['HBB-ENSG2'];  // user picked HBB / updateSelectizeInput set it
  assert.strictEqual(api.end(s), false);
  assert.deepStrictEqual(s.items, ['HBB-ENSG2']);
  assert.strictEqual(s.settings.placeholder, undefined);
  assert.strictEqual(s.attrs.placeholder, undefined);
});

test('the old option is put back when a server-side search dropped it', () => {
  const s = fakeSelectize();
  api.begin(s);
  delete s.options['ATF4-ENSG1'];
  assert.strictEqual(api.end(s), true);
  assert.deepStrictEqual(s.items, ['ATF4-ENSG1']);
});

test('multi-selects, empty boxes and locked boxes are left alone; repeated begin keeps one blur hook', () => {
  assert.strictEqual(api.begin(fakeSelectize({ mode: 'multi', maxItems: null })), false);
  assert.strictEqual(api.begin(fakeSelectize({ value: null })), false);
  const locked = fakeSelectize(); locked.isLocked = true;
  assert.strictEqual(api.begin(locked), false);
  const s = fakeSelectize();
  api.begin(s); api.end(s); api.begin(s);
  assert.strictEqual(s.handlers.blur.length, 1);
  assert.strictEqual(api.end(s), true);
  assert.strictEqual(api.end(s), false, 'second end is a no-op');
});
