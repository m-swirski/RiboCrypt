// Open the tab a URL asks for while the page loads, before Shiny connects. The server did this after the
// session started (reactive_url() for "#home", "#Samples", ...; rc_apply_view_request() for "?level=..."
// links): a round trip that showed the default tab for 1-2 s first. It now finds the tab already selected.
// Hashes that name no tab (old page names, "#MegaBrowser?motif=TIS") are left to the server as before.
(function () {
  // Navbar tab of a view request in the query string: the JS twin of rc_view_request_tab() (R/app_v2_navigation.R;
  // tests/testthat/test_speed_startup.R compares the two). null: not a level request.
  function tabForQuery(search) {
    var q;
    try { q = new URLSearchParams(search || ''); } catch (e) { return null; }
    var level = q.get('level'), target = q.get('target');
    if (!level) return q.get('motif') ? 'metalocus' : null;
    var mode = (q.get('mode') || '').toLowerCase();
    if (mode === 'tracks') target = 'browser'; else if (mode === 'heatmap') target = 'megabrowser'; else if (mode === 'ortholog') target = 'ortholog';
    if (level === 'single_locus') return target === 'browser' ? 'browser' : target === 'ortholog' ? 'ortholog' : 'MegaBrowser';
    // old links to the removed Select > Browse sub-page open Single locus > Tracks
    var browse = function (v) { return ['browse', 'browser', 'tracks'].indexOf((v || '').toLowerCase()) !== -1; };
    if (level === 'select' && (browse(q.get('tab')) || browse(q.get('view')))) return 'browser';
    if (level === 'data') return q.get('run') && !q.get('study') ? 'Samples' : 'Studies';
    var tabs = {meta_loci: 'metalocus', global: 'global', translons: 'Predicted Translons', qc: 'qc',
                codon_atlas: 'codon_atlas', gene_card: 'gene_card', select: 'Observatory'};
    return Object.prototype.hasOwnProperty.call(tabs, level) ? tabs[level] : null;
  }
  // Tab named by the hash ("#home"); null when the hash carries a request ("#MegaBrowser?motif=TIS")
  function tabForHash(hash) {
    if (!hash || hash.length < 2 || hash.indexOf('?') !== -1) return null;
    try { return decodeURIComponent(hash.slice(1)); } catch (e) { return null; }
  }
  // Pane selector of a navbar link: its href when that names an element ("#tab-123-1"), else null. A dropdown toggle
  // ("Single locus", href "#") can be the last parsed link while the page loads: querySelector('#') throws.
  function paneSelector(href) {
    return typeof href === 'string' && /^#[A-Za-z][\w-]*$/.test(href) ? href : null;
  }
  if (typeof module !== 'undefined' && module.exports) { module.exports = {tabForQuery: tabForQuery, tabForHash: tabForHash, paneSelector: paneSelector}; return; }

  var opened = false;
  function openTab() {
    if (opened) return;
    opened = true;
    var value = tabForQuery(window.location.search) || tabForHash(window.location.hash);
    if (!value) return;
    var links = document.querySelectorAll('#navbarID a[data-value]');
    for (var i = 0; i < links.length; i++) {
      var link = links[i];
      if (link.getAttribute('data-value') !== value) continue;
      if (link.classList.contains('active')) return;
      if (window.bootstrap && window.bootstrap.Tab) window.bootstrap.Tab.getOrCreateInstance(link).show();
      else if (window.jQuery && window.jQuery.fn.tab) window.jQuery(link).tab('show');
      return;
    }
  }
  // Try as soon as the navbar and its panes are parsed (animation frames run between parser chunks), so the
  // default tab is not painted first; DOMContentLoaded is the last attempt.
  var done = false;
  function attempt() {
    if (done) return;
    var links = document.querySelectorAll('#navbarID a[data-value]');
    var last = links.length ? links[links.length - 1] : null;
    var sel = last ? paneSelector(last.getAttribute('href')) : null;
    var pane = sel ? document.querySelector(sel) : null;
    if (document.readyState !== 'loading' || (pane && window.bootstrap)) { done = true; openTab(); return; }
    window.requestAnimationFrame(attempt);
  }
  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', attempt);
    window.requestAnimationFrame(attempt);
  } else attempt();
}());
