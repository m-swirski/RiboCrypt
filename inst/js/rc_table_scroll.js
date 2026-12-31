// Horizontal scroll of the DataTables (scrollX), loaded once per page by rc_table_scroll_script() (R/rc_table.R).
//
// DT (datatables.js, "show hide" handler of the filter row) sets overflow: visible on .dataTables_scrollHead and
// .dataTables_scrollBody while a slider / factor filter is open, so that its popup is not clipped by the header.
// An element with overflow: visible has no scroll offset: the table jumped to the left end on the first click on
// a filter box, away from the clicked column. The table CSS (rc_table_css()) pins the overflow of both boxes;
// here the popup gets position: fixed instead, which no overflow clips.
(function (root) {
  function placement(anchor, popup, viewport, gap) {
    var left = Math.max(gap, Math.min(anchor.left, viewport.width - popup.width - gap));
    var below = anchor.bottom, above = anchor.top - popup.height;
    var top = below + popup.height > viewport.height - gap && above >= gap ? above : below;
    return { left: left, top: top };
  }
  // The header follows the body (DataTables). A header that scrolled by itself (focus or Tab on a header cell
  // outside the view) must take the body with it. `last`: the body offset the header was last asked to follow.
  function bodyFollows(head, headMax, body, last) {
    if (Math.abs(head - body) <= 2) return false;
    if (Math.abs(head - last) <= 2) return false;               // the header is catching up with the body
    if (head >= headMax - 1 && last > head) return false;       // clamped at its own right end
    return true;
  }
  // Set the column filters of a table from code. A filter lives in three places: the box (with its clear icon), the
  // slider or option list, and the search text DataTables applies. DT's own handlers keep the three together when the
  // user edits a box, so the value goes through them; draws are held back until every column is set, then one draw.
  // Setting only the box left the old range on the slider (nightly QA 2026-12-31).
  function applyFilters($, table, cells, columns, global) {
    var hold = true, before = [], changed = false;
    function wait() { if (hold) return false; }
    var node = $(table.table().node());
    node.on("preDraw.dt.rcFilters", wait);
    try {
      cells.each(function (i) {
        var value = columns[i] || "", input = $(this).children("div").first().children("input");
        before[i] = table.column(i).search();
        if (!input.length || (before[i] === value && input.val() === value)) return;
        var number = ["number", "integer", "date", "time"].indexOf($(this).attr("data-type")) >= 0;
        input.val(value).trigger("input", [true]);
        if (number && value !== "") input.trigger("change");
        input.parent().removeClass("has-error");
        if (table.column(i).search() !== value && !number) table.column(i).search(value);
        if (table.column(i).search() !== before[i]) changed = true;
      });
      if (table.search() !== global) { table.search(global); changed = true; }
    } finally {
      hold = false;
      node.off("preDraw.dt.rcFilters", wait);
    }
    if (changed) table.draw();
    return changed;
  }
  if (typeof module !== "undefined" && module.exports) module.exports = { placement: placement, bodyFollows: bodyFollows, applyFilters: applyFilters };
  if (typeof document === "undefined" || root.rcTableScroll) return;
  // Fixed column widths of one table (rc_table_column_plan() in R/rc_table.R): one <style> per table id
  function columnPlan(id, css) {
    var key = "rc-table-plan-" + id, el = document.getElementById(key);
    if (!el) { el = document.createElement("style"); el.id = key; document.head.appendChild(el); }
    if (el.textContent !== css) el.textContent = css;
  }
  root.rcTableScroll = { placement: placement, bodyFollows: bodyFollows, applyFilters: applyFilters, columnPlan: columnPlan };
  // A value cut by its column shows in full on hover
  root.jQuery(document).on("mouseenter", ".dataTables_scrollBody tbody td", function () {
    if (this.scrollWidth > this.clientWidth) { if (!this.title) { this.title = this.textContent; this.rcCut = true; } }
    else if (this.rcCut) { this.removeAttribute("title"); this.rcCut = false; }
  });

  var open = null; // {anchor, popup, width} of the open filter popup
  function place() {
    if (!open || !open.popup.isConnected) { open = null; return; }
    var s = open.popup.style, a = open.anchor.getBoundingClientRect();
    s.position = "fixed"; s.margin = "0";
    if (open.width) s.width = a.width + "px";
    var p = open.popup.getBoundingClientRect();
    var to = placement(a, p, { width: document.documentElement.clientWidth, height: root.innerHeight }, 4);
    s.left = to.left + "px"; s.top = to.top + "px";
    // an ancestor with a transform is the containing block of a fixed box: correct for it
    p = open.popup.getBoundingClientRect();
    if (Math.abs(p.left - to.left) > 1) s.left = (2 * to.left - p.left) + "px";
    if (Math.abs(p.top - to.top) > 1) s.top = (2 * to.top - p.top) + "px";
  }
  function onShow() {
    var td = this.parentNode, select = this.querySelector("select");
    if (select && select.selectize) {        // factor filter: the box stays in the cell, its option list floats
      var sel = select.selectize;
      sel.positionDropdown = function () {
        open = { anchor: sel.$control[0], popup: sel.$dropdown[0], width: true };
        place();
      };
    } else {                                 // number / date filter: the slider box floats under the filter box
      open = { anchor: td.querySelector("input") || td, popup: this, width: false };
      place();
      root.requestAnimationFrame(place);     // DT sets the box width after "show"
    }
  }
  var cell = ".dataTables_scrollHead thead td > div";
  root.jQuery(document).on("show", cell, onShow).on("hide", cell, function () { open = null; });
  root.addEventListener("resize", place);
  document.addEventListener("scroll", function (e) {
    var t = e.target;
    if (t.classList && t.classList.contains("dataTables_scrollBody")) {
      t.rcLastLeft = t.scrollLeft;
    } else if (t.classList && t.classList.contains("dataTables_scrollHead")) {
      var body = t.parentNode.querySelector(".dataTables_scrollBody");
      if (body && bodyFollows(t.scrollLeft, t.scrollWidth - t.clientWidth, body.scrollLeft, body.rcLastLeft || 0)) {
        body.scrollLeft = t.scrollLeft;
      }
    }
    if (open && !open.popup.contains(t)) place();
  }, true);
})(typeof window !== "undefined" ? window : this);
