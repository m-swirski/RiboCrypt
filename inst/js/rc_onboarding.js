// RiboCrypt onboarding (app v2 phase 3, workflow T8): first-visit strip and the "?" help popover.
// Strip: shown once per browser (localStorage key rc_onboarding_v1), never on shared links (level= in the URL).
// Popover: window.rcHelp.open(section, {title, text}, anchorElement); "Read more in the tutorial" asks the server
// (input rc_help_more) to open the tutorial section with a back-link. No dependency besides Shiny.
(function () {
  if (window.rcHelp) return;
  var KEY = 'rc_onboarding_v1';
  function seen() { try { return window.localStorage.getItem(KEY) !== null; } catch (e) { return false; } }
  function remember() { try { window.localStorage.setItem(KEY, String(Date.now())); } catch (e) { /* private mode: shown again next time */ } }
  function sharedLink() { return /[?&](level|motif)=/.test(window.location.search + window.location.hash); }

  function initStrip() {
    var strip = document.getElementById('rc-onboarding');
    if (!strip || strip.getAttribute('data-bound')) return;
    strip.setAttribute('data-bound', '1');
    if (!seen() && !sharedLink()) strip.hidden = false;
    var hide = function () { remember(); strip.hidden = true; };
    var ok = document.getElementById('rc-onboarding-dismiss'), ex = document.getElementById('rc-onboarding-example');
    if (ok) ok.addEventListener('click', hide);
    if (ex) ex.addEventListener('click', remember);
  }

  var pop = null;
  function close() { if (pop) { pop.remove(); pop = null; } }
  function esc(s) { var d = document.createElement('div'); d.textContent = s == null ? '' : String(s); return d.innerHTML; }
  window.rcHelp = {
    open: function (section, info, anchor) {
      close();
      pop = document.createElement('div');
      pop.className = 'rc-help-pop'; pop.setAttribute('role', 'dialog'); pop.setAttribute('aria-label', 'Help: ' + info.title);
      pop.innerHTML = '<button type="button" class="rc-help-close" aria-label="Close">×</button>' +
        '<div class="rc-help-title">' + esc(info.title) + '</div><p class="rc-help-text">' + esc(info.text) + '</p>' +
        '<a href="#" class="rc-help-more">Read more in the tutorial</a>';
      document.body.appendChild(pop);
      var r = anchor && anchor.getBoundingClientRect ? anchor.getBoundingClientRect() : { left: 20, bottom: 80, top: 60 };
      var w = Math.min(360, window.innerWidth - 24);
      pop.style.width = w + 'px';
      var left = Math.max(12, Math.min(r.left, window.innerWidth - w - 12));
      var top = r.bottom + 8;
      if (top + pop.offsetHeight > window.innerHeight - 8) top = Math.max(8, r.top - pop.offsetHeight - 8);
      pop.style.left = left + 'px'; pop.style.top = top + 'px';
      pop.querySelector('.rc-help-close').addEventListener('click', close);
      pop.querySelector('.rc-help-more').addEventListener('click', function (e) {
        e.preventDefault(); close();
        if (window.Shiny && Shiny.setInputValue) Shiny.setInputValue('rc_help_more', { section: section, n: Date.now() }, { priority: 'event' });
      });
      return false;
    },
    close: close
  };
  document.addEventListener('click', function (e) {
    if (pop && !e.target.closest('.rc-help-pop') && !e.target.closest('.shinyhelper-container, .rc-help-btn, [onclick*="fakeClick"]')) close();
  });
  document.addEventListener('keydown', function (e) { if (e.key === 'Escape') close(); });
  window.addEventListener('scroll', function () { close(); }, { passive: true });

  function register() {
    if (window.rcHelpRegistered || !window.Shiny || !Shiny.addCustomMessageHandler) return;
    window.rcHelpRegistered = true;
    Shiny.addCustomMessageHandler('rc-scroll-to', function (m) {
      // the tutorial is rendered on its first visit: wait for the section (up to 8 s), then scroll
      var tries = 0;
      (function go() {
        var el = document.getElementById(m.id);
        if (el && el.offsetParent !== null) { el.scrollIntoView({ behavior: 'auto', block: 'start' }); return; }
        if (++tries < 40) setTimeout(go, 200);
      })();
    });
  }
  register(); initStrip();
  if (window.jQuery) jQuery(document).on('shiny:connected shiny:sessioninitialized', function () { register(); initStrip(); });
  document.addEventListener('DOMContentLoaded', initStrip);
})();
