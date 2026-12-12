// One "no WebGL" notice for the whole app (QA 2026-12-12 #20).
// plotly.js draws its own full-size grey overlay (div.no-webgl, "WebGL is not supported by your browser ...") on
// every graph or subplot whose WebGL context fails: a Tracks view got one copy per panel, more after each redraw,
// and the overlays hid the axes and annotation that still draw as SVG. This script hides those overlays and shows
// ONE dismissible capability notice the first time plotly reports that WebGL is missing.
(function (root, factory) {
  var api = factory();
  if (typeof module === 'object' && module.exports) module.exports = api;
  if (typeof window !== 'undefined' && typeof document !== 'undefined' && !(typeof module === 'object' && module.exports))
    api.install(window, document);
}(this, function () {
  var NOTICE_ID = 'rc-no-webgl-notice';
  var TEXT = 'This browser cannot use WebGL, so some dense tracks, heatmap layers and point clouds are not drawn. ' +
    'Axes and annotation still show, and Export / Download gives the data. For the full plots, enable hardware ' +
    'acceleration or use another browser.';
  var CSS = '.no-webgl{display:none !important;}' +
    '#' + NOTICE_ID + '{position:fixed;left:16px;right:16px;bottom:16px;z-index:2000;max-width:720px;margin:0 auto;' +
    'padding:10px 40px 10px 14px;background:#fff8e6;border:1px solid #f0d58c;border-radius:10px;color:#4a3b07;' +
    'font-size:.92rem;box-shadow:0 2px 10px rgba(0,0,0,.12);}' +
    '#' + NOTICE_ID + ' button{position:absolute;top:6px;right:8px;border:0;background:none;font-size:1.2rem;line-height:1;cursor:pointer;color:inherit;}';

  function isOverlay(node) {
    return !!(node && node.nodeType === 1 && node.classList && node.classList.contains('no-webgl'));
  }
  function containsOverlay(node) {
    if (isOverlay(node)) return true;
    return !!(node && node.nodeType === 1 && node.querySelector && node.querySelector('.no-webgl'));
  }
  // returns true when the notice was added now, false when it already exists (shown or dismissed)
  function showNotice(doc) {
    if (doc.getElementById(NOTICE_ID)) return false;
    var d = doc.createElement('div');
    d.id = NOTICE_ID; d.className = 'rc-no-webgl-notice'; d.setAttribute('role', 'status');
    var p = doc.createElement('span'); p.textContent = TEXT; d.appendChild(p);
    var b = doc.createElement('button'); b.type = 'button'; b.setAttribute('aria-label', 'Close'); b.textContent = '×';
    b.addEventListener('click', function () { d.style.display = 'none'; });  // kept in the page: never shown twice
    d.appendChild(b);
    (doc.body || doc.documentElement).appendChild(d);
    return true;
  }
  function addStyle(doc) {
    if (doc.getElementById(NOTICE_ID + '-css')) return;
    var s = doc.createElement('style'); s.id = NOTICE_ID + '-css'; s.textContent = CSS;
    (doc.head || doc.documentElement).appendChild(s);
  }
  function onMutations(doc, records) {
    for (var i = 0; i < records.length; i++) {
      var added = records[i].addedNodes || [];
      for (var j = 0; j < added.length; j++) if (containsOverlay(added[j])) { showNotice(doc); return true; }
    }
    return false;
  }
  function install(win, doc) {
    if (win.rcNoWebglBound) return;
    win.rcNoWebglBound = true;
    addStyle(doc);
    function start() {
      if (doc.querySelector('.no-webgl')) showNotice(doc);
      if (typeof win.MutationObserver !== 'function') return;
      new win.MutationObserver(function (records) { onMutations(doc, records); })
        .observe(doc.body || doc.documentElement, { childList: true, subtree: true });
    }
    if (doc.readyState === 'loading') doc.addEventListener('DOMContentLoaded', start); else start();
  }
  return { NOTICE_ID: NOTICE_ID, TEXT: TEXT, CSS: CSS, isOverlay: isOverlay, containsOverlay: containsOverlay,
           showNotice: showNotice, onMutations: onMutations, install: install };
}));
