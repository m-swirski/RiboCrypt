// Open the tab named in the URL hash ("#home", "#Samples", "#tutorial", ...) while the page loads, before
// Shiny connects. The server did this after the session started (reactive_url(): a round trip that
// showed the default tab for 1-2 s first); it now finds the tab already selected. Hashes that name no
// tab (old page names, "#MegaBrowser?motif=TIS" requests) are left to the server as before.
(function () {
  var opened = false;
  function openHashTab() {
    if (opened) return;
    opened = true;
    var hash = window.location.hash || '';
    if (hash.length < 2 || hash.indexOf('?') !== -1) return;
    var value;
    try { value = decodeURIComponent(hash.slice(1)); } catch (e) { return; }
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
    var pane = last && last.getAttribute('href') ? document.querySelector(last.getAttribute('href')) : null;
    if (document.readyState !== 'loading' || (pane && window.bootstrap)) { done = true; openHashTab(); return; }
    window.requestAnimationFrame(attempt);
  }
  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', attempt);
    window.requestAnimationFrame(attempt);
  } else attempt();
}());
