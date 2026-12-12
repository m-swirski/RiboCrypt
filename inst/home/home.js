// RiboCrypt Home: interactive atlas tree (paper Fig. 1A). Topology, clades, silhouettes and their layout (icon
// positions, leader lines from the names, arcs of shared icons: precomputed by inst/scripts/build_home_atlas_tree.R)
// come from atlas_tree.json; library / study counts come from the session (message "rc-home-atlas") and are joined
// by species name. Click / Enter on a species sets input$home_select_species.
(function () {
  'use strict';
  const NS = 'http://www.w3.org/2000/svg';
  // Radii in viewBox units (centre 0,0) and name font size; atlas_tree.json (geom) overrides them, so the precomputed
  // silhouette layout and the drawing always agree
  const G = { R0: 150, R1: 296, B0: 306, BK: 22, LAB: 398, FS: 15, HOVER: 2.2, HOVER_TOUCH: 1.4 };
  const useGeom = tree => Object.assign(G, tree.geom || {});
  // Hover enlargement of the silhouettes: only where a real hover exists (mouse); touch keeps the old 1.4x without a shift
  const hoverScale = () => (typeof window !== 'undefined' && window.matchMedia && window.matchMedia('(hover: hover) and (pointer: fine)').matches) ? G.HOVER : G.HOVER_TOUCH;
  const EXTRA = { Viruses: '#a3a59c', Unclassified: '#b8c0bc' };
  const PHONE_WIDTH = 640;

  const fmt = n => Number(n || 0).toLocaleString('en-US');
  const plural = (n, one, many) => `${fmt(n)} ${Number(n) === 1 ? one : many}`;
  const short = s => /^\S+ \S/.test(s) ? s.replace(/^(\S)\S* /, '$1. ') : s;
  const esc = s => String(s == null ? '' : s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/"/g, '&quot;');
  // name on the wheel: the tip's label where the build gives one (Synechocystis), else "G. species"
  const wheelName = t => t.label || short(t.species);
  const has = v => v !== null && v !== undefined && v !== '' && v !== 'NA';
  // species_info fields of a catalog row (R: rc_home_species_info(); NA without species_info.csv)
  const INFO = ['display', 'binomial', 'common_name', 'taxid', 'kingdom', 'lineage', 'strain', 'assembly', 'annotation',
    'genetic_code', 'mito_genetic_code'];
  const dispName = r => (r && has(r.display)) ? r.display : r.name;

  // ---- geometry (pure) ----
  // n = width of the circle in tip slots (span: emphasised species have wider slots; n_tips in old json files)
  function angle(y, n, gap) { return -Math.PI / 2 + 2 * Math.PI * (y + 0.5) / (n + gap); }
  function span(tree) { return tree.span || tree.n_tips; }
  function pt(r, a) { return [+(r * Math.cos(a)).toFixed(2), +(r * Math.sin(a)).toFixed(2)]; }
  function arc(r, a0, a1) {
    const p0 = pt(r, a0), p1 = pt(r, a1), large = Math.abs(a1 - a0) > Math.PI ? 1 : 0, sweep = a1 > a0 ? 1 : 0;
    return `M${p0}A${r},${r} 0 ${large} ${sweep} ${p1}`;
  }
  function sector(r0, r1, a0, a1) {
    const large = a1 - a0 > Math.PI ? 1 : 0;
    return `M${pt(r0, a0)}L${pt(r1, a0)}A${r1},${r1} 0 ${large} 1 ${pt(r1, a1)}L${pt(r0, a1)}A${r0},${r0} 0 ${large} 0 ${pt(r0, a0)}Z`;
  }
  // One path string per group from the cladogram segments [x, y, xend, yend, group]
  function branchPaths(tree) {
    const rr = d => G.R0 + d / tree.max_depth * (G.R1 - G.R0), out = {};
    tree.segments.forEach(([x, y, xe, ye, g]) => {
      const a = angle(y, span(tree), tree.gap), ae = angle(ye, span(tree), tree.gap);
      const d = y === ye ? `M${pt(rr(x), a)}L${pt(rr(xe), a)}` : arc(rr(x), a, ae);
      out[g] = (out[g] || '') + d;
    });
    return out;
  }
  function barTop(libraries) { return G.B0 + G.BK * Math.log10(Number(libraries || 0) + 1); }
  // Silhouette positions (precomputed): angle and radius of the centre, longest side
  function iconLayout(tree) { return (tree.icons || []).map(ic => ({ a: ic.a, r: ic.r, size: ic.size })); }

  // Session catalog (columns or rows) -> map species -> record; tips joined by name and aliases
  function catalogRows(c) {
    if (Array.isArray(c)) return c;
    return (c.name || []).map((name, i) => {
      const r = { name, clade: c.clade[i], libraries: c.libraries[i], studies: c.studies[i],
        collection: c.collection[i], experiment: c.experiment[i] };
      INFO.forEach(k => { if (c[k] && has(c[k][i])) r[k] = c[k][i]; });
      return r;
    });
  }
  function joinTips(tree, rows) {
    const by = new Map(rows.map(r => [r.name, r])), used = new Set();
    // renamed species (SARS-CoV-2 -> Betacoronavirus pandemicum): the tree tip still finds its row by binomial / display name
    rows.forEach(r => ['binomial', 'display'].forEach(k => { if (has(r[k]) && !by.has(r[k])) by.set(r[k], r); }));
    const tips = tree.tips.map(t => {
      const names = [t.species].concat(t.aliases || []), hits = names.map(n => by.get(n)).filter(Boolean);
      hits.forEach(h => used.add(h.name));
      const target = hits.find(h => h.collection) || hits.find(h => h.experiment) || null;
      const info = hits.find(h => has(h.taxid) || has(h.display)) || null;
      return Object.assign({}, t, { info, libraries: hits.reduce((s, h) => s + Number(h.libraries || 0), 0),
        studies: hits.reduce((s, h) => s + Number(h.studies || 0), 0), target });
    });
    const extra = rows.filter(r => !used.has(r.name) && Number(r.libraries) > 0);
    return { tips, extra };
  }
  function selection(rec) {
    return { species: rec.name, collection: rec.collection || null, experiment: rec.experiment || null };
  }

  // ---- DOM ----
  function el(name, attrs, parent, text) {
    const e = document.createElementNS(NS, name);
    Object.entries(attrs || {}).forEach(([k, v]) => e.setAttribute(k, v));
    if (text !== undefined) e.textContent = text;
    if (parent) parent.appendChild(e);
    return e;
  }
  function choose(rec) {
    if (!rec || !window.Shiny) return;
    window.Shiny.setInputValue('home_select_species', selection(rec), { priority: 'event' });
  }
  // Species details of the hover (species_info.csv): name lines, then a compact field list
  function infoHtml(info, species) {
    if (!info) return { head: `<b><i>${esc(species)}</i></b>`, body: '' };
    const bin = has(info.binomial) ? info.binomial : species, disp = has(info.display) ? info.display : bin;
    let head = disp !== bin ? `<b>${esc(disp)}</b> <i>${esc(bin)}</i>` : `<b><i>${esc(bin)}</i></b>`;
    if (has(info.common_name) && info.common_name !== disp) head += `<br><span class="rc-home-common">${esc(info.common_name)}</span>`;
    const gc = has(info.genetic_code) ? info.genetic_code + (has(info.mito_genetic_code) ? ` (mito ${info.mito_genetic_code})` : '') : null;
    const rows = [['Taxid', info.taxid], ['Lineage', info.lineage], ['Strain', info.strain], ['Assembly', info.assembly],
      ['Annotation', info.annotation], ['Genetic code', gc]].filter(r => has(r[1]));
    const body = rows.length ? '<dl class="rc-home-info">' + rows.map(([k, v]) => `<dt>${k}</dt><dd>${esc(v)}</dd>`).join('') + '</dl>' : '';
    return { head, body };
  }
  // same rule as rc_home_click_target() (R/page_home.R): Tracks on the merged track; Select only without one
  function opensSelect(target) {
    const merged = 'all_merged-' + String(target.name || '').replace(/ /g, '_');
    return !!target.collection && String(target.experiment || '').toLowerCase() !== merged.toLowerCase();
  }
  // A tip without a collection in this session has no counts here (its sample-sheet count is in Atlas in numbers):
  // "no browsable collection", not "0 libraries, 0 studies" (QA round 2, item 15)
  function countText(t, sep) {
    if (!t.target && !(Number(t.libraries) > 0)) return 'no browsable collection';
    return `${plural(t.libraries, 'library', 'libraries')}${sep}${plural(t.studies, 'study', 'studies')}`;
  }
  function tipText(t, colour) {
    const hint = !t.target ? (Number(t.libraries) > 0 ? 'not available in this session' : 'sample-sheet counts: Data > Atlas in numbers')
      : opensSelect(t.target) ? 'Click to open in Select' : 'Click to open its tracks (Single locus)';
    const h = infoHtml(t.info, t.species);
    return `${h.head}<br><span class="rc-home-dot" style="background:${colour}"></span>${esc(t.group)}` +
      `<br>${countText(t, ' · ')}${h.body}<br><small>${hint}</small>`;
  }

  // Hover on a silhouette: the species it stands for (one image can stand for neighbouring species of a family)
  function iconText(ic, members, colour, group, single) {
    const n = members.length, libs = members.reduce((s, m) => s + Number(m.t.libraries || 0), 0);
    if (n === 1) return tipText(members[0].t, colour);
    const names = members.map(m => `<i>${esc(wheelName(m.t))}</i>`).join(', ');
    return `<b>${n} species share this silhouette</b><br><span class="rc-home-dot" style="background:${colour}"></span>${esc(group)}` +
      `<br>${names}<br>${plural(libs, 'library', 'libraries')}<br><small>Image: ${esc(ic.title)}. ${single ? 'Click to open the available species' : 'Click a name to open that species'}</small>`;
  }

  function drawTree(root, tree, joined, totals) {
    const svg = root.querySelector('#rc-home-atlas'), tip = root.querySelector('#rc-home-tooltip');
    useGeom(tree);
    const colours = Object.fromEntries(tree.groups.map(g => [g.name, g.colour]));
    const n = span(tree), gap = tree.gap, slot = 2 * Math.PI / (n + gap), icons = iconLayout(tree);
    const hs = hoverScale(), hover = hs > G.HOVER_TOUCH;
    // the viewBox keeps the resting size; an enlarged icon may reach past it (the svg has overflow:visible, the card padding takes it)
    const view = tree.view || Math.ceil(Math.max(G.LAB + 160, ...icons.map(p => p.r + p.size / 2)) + 8);
    svg.replaceChildren();
    svg.setAttribute('viewBox', `${-view} ${-view} ${2 * view} ${2 * view}`);
    const defs = el('defs', {}, svg);
    tree.groups.forEach((g, i) => {
      const f = el('filter', { id: `rc-home-tint-${i}`, 'color-interpolation-filters': 'sRGB' }, defs);
      el('feFlood', { 'flood-color': g.colour }, f);
      el('feComposite', { in2: 'SourceAlpha', operator: 'in' }, f);
    });
    const layer = cls => el('g', { class: cls }, svg);
    // icon hit boxes come after the species sectors: an icon answers for its own species, not for the sector it lies in
    // (separate transparent rects, so the images can be re-appended and enlarged without changing what the pointer is over)
    const lBranch = layer('rc-home-branches'), lGuide = layer('rc-home-guides'), lBar = layer('rc-home-bars'),
      lLead = layer('rc-home-leaders'), lLab = layer('rc-home-labels'), lIcon = layer('rc-home-icons'), lHit = layer('rc-home-hits'),
      lIconHit = layer('rc-home-iconhits');
    lBranch.setAttribute('aria-hidden', 'true'); lIcon.setAttribute('aria-hidden', 'true'); lLead.setAttribute('aria-hidden', 'true');
    lLab.style.fontSize = `${G.FS}px`;
    Object.entries(branchPaths(tree)).forEach(([g, d]) =>
      el('path', { d, stroke: tree.groups[g].colour, class: 'rc-home-branch' }, lBranch));
    // clade arcs (consecutive tips of one group) between tree and bars
    let start = 0;
    joined.tips.forEach((t, i) => {
      const next = joined.tips[i + 1];
      if (next && next.group === t.group) return;
      el('path', { d: arc(G.R1 + 5, angle(joined.tips[start].y - 0.42, n, gap), angle(t.y + 0.42, n, gap)),
        stroke: colours[t.group], class: 'rc-home-cladearc' }, lGuide);
      start = i + 1;
    });
    // log scale in the gap
    const as = angle(n + gap / 2 - 0.5, n, gap);
    el('path', { d: `M${pt(G.B0, as)}L${pt(barTop(1000), as)}`, class: 'rc-home-scale' }, lGuide);
    [[1, '1'], [10, '10'], [100, '100'], [1000, '1k']].forEach(([v, lab]) => {
      const p = pt(barTop(v), as - 0.012);
      el('text', { x: p[0], y: p[1], class: 'rc-home-scaletext', 'text-anchor': 'end', 'dominant-baseline': 'middle' }, lGuide, lab);
    });
    const tipEls = [], bySpecies = new Map();
    let rovingSet = false;
    // species -> its silhouette and connector (leader line, arc of a shared icon): hovering / focusing a species
    // enlarges its icon and thickens its connector (CSS .rc-home-icon-hover, .rc-home-lead-hover)
    const iconsOf = new Map();
    const iconOn = (ic, on) => {
      // SVG has no z-index: re-append to draw the enlarged icon over its neighbours, and force a reflow so the transition still runs
      if (on && ic.img.parentNode && ic.img.parentNode.lastChild !== ic.img) { ic.img.parentNode.appendChild(ic.img); ic.img.getBoundingClientRect(); }
      ic.img.classList.toggle('rc-home-icon-hover', on);
      ic.lines.forEach(l => l.classList.toggle('rc-home-lead-hover', on));
    };
    const iconHover = (t, on) => (iconsOf.get(t.species) || []).forEach(ic => iconOn(ic, on));
    const place = (ev, box0) => {
      const box = root.getBoundingClientRect(), r = ev && ev.clientX !== undefined ? { x: ev.clientX, y: ev.clientY } :
        (b => ({ x: b.left + b.width / 2, y: b.top + b.height / 2 }))(box0.getBoundingClientRect());
      const x = Math.min(r.x - box.left + 14, box.width - 300);
      tip.style.left = `${Math.max(4, x)}px`; tip.style.top = `${r.y - box.top + 14}px`;
    };
    joined.tips.forEach((t, i) => {
      const a = angle(t.y, n, gap), deg = a * 180 / Math.PI, colour = colours[t.group] || '#999', off = !t.target;
      el('path', { d: `M${pt(G.R1, a)}L${pt(G.B0 - 1, a)}`, class: 'rc-home-guide' }, lGuide);
      if (t.libraries > 0) el('path', { d: sector(G.B0, barTop(t.libraries), a - slot * 0.4, a + slot * 0.4), fill: colour }, lBar);
      const left = deg > 90 && deg < 270, p = pt(G.LAB, a);
      const lab = el('text', { x: p[0], y: p[1], class: 'rc-home-label' + (off ? ' rc-home-off' : ''), fill: off ? '#a9b3b1' : colour,
        'text-anchor': left ? 'end' : 'start', 'dominant-baseline': 'middle',
        transform: `rotate(${(left ? deg + 180 : deg).toFixed(2)} ${p[0]} ${p[1]})` }, lLab, wheelName(t));
      if (t.scale && t.scale !== 1) lab.style.fontSize = `${(G.FS * t.scale).toFixed(2)}px`;   // emphasis of the most-studied species (build script)
      const hit = el('path', { d: sector(G.R1 - 6, view, a - slot * (t.slot || 1) / 2, a + slot * (t.slot || 1) / 2), class: 'rc-home-hit',
        // roving tabindex (QA round 2, item 17): one Tab stop for the whole tree, arrows move between species
        tabindex: -1, role: 'button', 'aria-disabled': off ? 'true' : 'false',
        'aria-label': `${t.species}, ${t.group}: ${countText(t, ', ')}` }, lHit);
      if (!off && !rovingSet) { hit.setAttribute('tabindex', 0); rovingSet = true; }
      hit.style.setProperty('--rc-clade', colour);
      const show = ev => {
        tip.innerHTML = tipText(t, colour); tip.style.display = 'block'; lab.classList.add('rc-home-hover'); iconHover(t, true);
        place(ev, lab);
      };
      const hide = () => { tip.style.display = 'none'; lab.classList.remove('rc-home-hover'); iconHover(t, false); };
      hit.addEventListener('mousemove', show); hit.addEventListener('focus', show);
      hit.addEventListener('focus', () => { if (off) return; tipEls.forEach(x => x.setAttribute('tabindex', -1)); hit.setAttribute('tabindex', 0); });
      hit.addEventListener('mouseleave', hide); hit.addEventListener('blur', hide);
      const go = () => { if (off) return; root.querySelectorAll('.rc-home-chosen').forEach(e => e.classList.remove('rc-home-chosen'));
        lab.classList.add('rc-home-chosen'); choose(t.target); };
      hit.addEventListener('click', go);
      hit.addEventListener('keydown', e => {
        if (e.key === 'Enter' || e.key === ' ') { e.preventDefault(); go(); return; }
        const step = { ArrowRight: 1, ArrowDown: 1, ArrowLeft: -1, ArrowUp: -1 }[e.key];
        if (!step) return;
        e.preventDefault();
        for (let k = 1; k <= tipEls.length; k++) {
          const j = (i + step * k + tipEls.length) % tipEls.length;
          if (tipEls[j].getAttribute('aria-disabled') !== 'true') {
            tipEls.forEach(x => x.setAttribute('tabindex', -1)); tipEls[j].setAttribute('tabindex', 0); tipEls[j].focus(); break;
          }
        }
      });
      tipEls.push(hit); bySpecies.set(t.species, { t, lab, go, colour, off });
    });
    // silhouettes: one per run of neighbouring species sharing an image, tied to its name(s) by a leader line; a run of
    // several species has an arc along its names (as in the paper figure). All positions are precomputed.
    const base = root.getAttribute('data-base') || 'rc-home/';
    (tree.icons || []).forEach((ic, k) => {
      const s = icons[k].size / Math.max(ic.w, ic.h), c = pt(icons[k].r, icons[k].a), members = (ic.species || []).map(sp => bySpecies.get(sp)).filter(Boolean);
      const group = (members[0] || {}).t ? members[0].t.group : null, g = tree.groups.findIndex(x => x.name === group), colour = colours[group] || '#999';
      const lines = [];
      if (ic.arc) lines.push(el('path', { d: ic.arc, stroke: colour, class: 'rc-home-runarc' }, lLead));
      if (ic.leader) lines.push(el('path', { d: ic.leader, stroke: colour, class: 'rc-home-lead' }, lLead));
      const img = el('image', { href: base + ic.file, x: (c[0] - ic.w * s / 2).toFixed(1), y: (c[1] - ic.h * s / 2).toFixed(1),
        width: (ic.w * s).toFixed(1), height: (ic.h * s).toFixed(1), filter: `url(#rc-home-tint-${Math.max(0, g)})` }, lIcon);
      img.style.setProperty('--rc-hs', hs);
      if (hover) { // grow outward (radially) so the enlarged icon does not cover its own label
        const sh = (hs - 1) * icons[k].size / 2;
        img.style.setProperty('--rc-hx', `${(sh * Math.cos(icons[k].a)).toFixed(1)}px`);
        img.style.setProperty('--rc-hy', `${(sh * Math.sin(icons[k].a)).toFixed(1)}px`);
      }
      const rec = { img, lines };
      (ic.species || []).forEach(sp => { if (!iconsOf.has(sp)) iconsOf.set(sp, []); iconsOf.get(sp).push(rec); });
      // the icon itself: hover marks every species it stands for; click opens the species when it stands for one
      const open = members.filter(m => !m.off);
      const box = el('rect', { x: img.getAttribute('x'), y: img.getAttribute('y'), width: img.getAttribute('width'), height: img.getAttribute('height'),
        class: 'rc-home-iconhit' + (open.length === 1 ? ' rc-home-icon-link' : '') }, lIconHit);
      const show = ev => {
        iconOn(rec, true); members.forEach(m => m.lab.classList.add('rc-home-hover'));
        tip.innerHTML = iconText(ic, members, colour, group, open.length === 1); tip.style.display = 'block'; place(ev, box);
      };
      const hide = () => { tip.style.display = 'none'; iconOn(rec, false); members.forEach(m => m.lab.classList.remove('rc-home-hover')); };
      box.addEventListener('mousemove', show); box.addEventListener('mouseleave', hide);
      box.addEventListener('click', () => { if (open.length === 1) open[0].go(); });
    });
    // centre
    [[`${fmt(totals.libraries)}`, -30, 'rc-home-c1'], ['libraries', -6, 'rc-home-c2'],
     [`${fmt(joined.tips.filter(t => t.libraries > 0).length + joined.extra.length)} species · ${fmt(totals.studies)} studies`, 22, 'rc-home-c3'], ['click a species', 46, 'rc-home-c4']]
      .forEach(([s, y, cls]) => el('text', { x: 0, y, class: cls, 'text-anchor': 'middle' }, svg, s));
  }

  function drawLegend(root, tree, joined) {
    const legend = root.querySelector('#rc-home-legend');
    legend.replaceChildren();
    tree.groups.filter(g => joined.tips.some(t => t.group === g.name)).forEach(g => {
      const s = document.createElement('span'), i = document.createElement('i');
      i.style.background = g.colour; s.append(i, document.createTextNode(g.name)); legend.append(s);
    });
  }

  function drawExtra(root, joined) {
    const box = root.querySelector('#rc-home-extra');
    box.replaceChildren();
    if (!joined.extra.length) return;
    box.append(document.createTextNode('Also available: '));
    joined.extra.forEach(r => { const b = button(r, `${dispName(r)} (${fmt(r.libraries)})`);
      if (has(r.binomial) || has(r.common_name)) b.setAttribute('title', [r.binomial, r.common_name, has(r.taxid) ? `taxid ${r.taxid}` : null].filter(has).join(' · '));
      box.append(b); });
  }

  function button(rec, label) {
    const b = document.createElement('button');
    b.type = 'button'; b.className = 'rc-home-chip'; b.textContent = label;
    b.setAttribute('aria-label', `${dispName(rec)}: ${plural(rec.libraries, 'library', 'libraries')}, ${plural(rec.studies, 'study', 'studies')}`);
    b.addEventListener('click', () => choose(rec));
    return b;
  }

  // Phone / narrow: clade-grouped list
  function drawList(root, tree, joined, rows) {
    const list = root.querySelector('#rc-home-list');
    list.replaceChildren();
    const colours = Object.assign({}, EXTRA, Object.fromEntries(tree.groups.map(g => [g.name, g.colour])));
    const recs = joined.tips.filter(t => t.target && t.libraries > 0)
      .map(t => Object.assign({}, t.info || {}, t.target, { name: t.species, clade: t.group, libraries: t.libraries, studies: t.studies }))
      .concat(joined.extra);
    const order = tree.groups.map(g => g.name).concat(Object.keys(EXTRA));
    order.forEach(g => {
      const items = recs.filter(r => r.clade === g).sort((a, b) => b.libraries - a.libraries);
      if (!items.length) return;
      const sec = document.createElement('section'), h = document.createElement('h4'), dot = document.createElement('i');
      dot.style.background = colours[g] || '#999';
      h.append(dot, document.createTextNode(`${g} · ${plural(items.reduce((s, r) => s + Number(r.libraries), 0), 'library', 'libraries')}`));
      sec.append(h);
      items.forEach(r => {
        const b = button(r, '');
        b.className = 'rc-home-row';
        const name = document.createElement('i'), count = document.createElement('span');
        name.textContent = dispName(r);
        if (has(r.common_name) && r.common_name !== dispName(r)) { const c = document.createElement('small'); c.className = 'rc-home-common'; c.textContent = ` ${r.common_name}`; name.append(c); }
        count.textContent = `${plural(r.libraries, 'library', 'libraries')} · ${plural(r.studies, 'study', 'studies')}`;
        b.append(name, count); sec.append(b);
      });
      list.append(sec);
    });
  }

  // Credits: image (linked to its PhyloPic page), author and licence (linked; CC BY-SA images need the licence link)
  function drawCredits(root, tree) {
    const box = root.querySelector('#rc-home-credits');
    if (!box || !(tree.icons || []).length) return;
    const p = box.querySelector('p'), seen = new Set();
    const link = (text, href) => { if (!href) return document.createTextNode(text);
      const a = document.createElement('a'); a.href = href; a.target = '_blank'; a.rel = 'noopener license'; a.textContent = text; return a; };
    p.replaceChildren();
    p.append('Silhouettes from ', link('PhyloPic', 'https://www.phylopic.org/'), ', trimmed, downscaled and tinted with the clade colour: ');
    tree.icons.forEach(ic => {
      if (seen.has(ic.file)) return;
      if (seen.size) p.append('; ');
      seen.add(ic.file);
      p.append(link(ic.title, ic.source), ` (${ic.author}, `, link(ic.licence_label || ic.licence, ic.licence_url), ')');
    });
    p.append('. Images under a share-alike licence (CC BY-SA) are shown in modified form under that same licence. A line ties each silhouette to its species; an arc marks neighbouring species of one family that share a silhouette, and some silhouettes show a close relative. Tree: Open Tree of Life induced subtree (cladogram).');
  }

  let treePromise = null, state = null;
  function render() {
    if (!state) return;
    const root = document.getElementById('rc-home-root');
    if (!root) return;
    if (!state.msg.phone && !root.clientWidth) return;   // Home tab hidden: draw when it is shown
    const narrow = state.msg.phone || root.clientWidth < PHONE_WIDTH;
    root.classList.toggle('rc-home-narrow', narrow);
    if (narrow) drawList(root, state.tree, state.joined, state.rows);
    else if (!root.querySelector('#rc-home-atlas').childNodes.length) drawTree(root, state.tree, state.joined, state.msg.totals);
  }
  // A visit that lands on another tab (deep link, e.g. straight to Tracks) does the atlas work (tree download,
  // join, legend) only after that tab's first render (first_render_gate.js) or when Home is opened
  let held = null;
  function landingBusy(root) {
    const gate = window.rcFirstRender;
    return !!gate && !gate.done && !root.clientWidth && !root.getClientRects().length;
  }
  function release() { if (held) { const m = held; held = null; receive(m); } }
  function receive(msg) {
    const root = document.getElementById('rc-home-root');
    if (!root) return;
    if (landingBusy(root)) { held = msg; return; }
    // the session sends what the page already embedded (rc-home-preload): nothing to redraw
    const sig = JSON.stringify([msg.catalog, msg.totals, !!msg.phone]);
    if (receive.sig === sig) return;
    receive.sig = sig;
    treePromise = treePromise || fetch((root.getAttribute('data-base') || 'rc-home/') + 'atlas_tree.json').then(r => r.json());
    treePromise.then(tree => {
      const rows = catalogRows(msg.catalog), joined = joinTips(tree, rows);
      state = { tree, rows, joined, msg };
      root.querySelector('#rc-home-atlas').replaceChildren();
      drawLegend(root, tree, joined); drawExtra(root, joined); drawCredits(root, tree); render();
    }).catch(e => { root.querySelector('#rc-home-legend').textContent = 'The atlas tree could not be loaded.'; console.error(e); });
  }
  if (typeof module !== 'undefined' && module.exports) {
    module.exports = { angle, pt, arc, sector, branchPaths, barTop, iconLayout, catalogRows, joinTips, selection, tipText, infoHtml, iconText, drawTree, drawList, drawCredits, useGeom, G };
    return;
  }
  let resizeTimer = null;
  window.addEventListener('resize', () => { clearTimeout(resizeTimer); resizeTimer = setTimeout(render, 200); });
  document.addEventListener('shown.bs.tab', () => { release(); render(); });
  document.addEventListener('rc:first-render', release);
  // Catalog embedded in the page (R: rc_home_preload_ui): draw while the page loads instead of after the
  // session has started (~1 s later). Phones are recognised as on the server (user agent).
  function preload() {
    const el = document.getElementById('rc-home-preload');
    if (!el || receive.sig) return;
    try {
      const msg = JSON.parse(el.textContent);
      msg.phone = /Android|iPhone|iPad|iPod/i.test(navigator.userAgent);
      receive(msg);
    } catch (e) { console.error(e); }
  }
  if (document.readyState === 'loading') document.addEventListener('DOMContentLoaded', preload); else preload();
  if (window.Shiny) window.Shiny.addCustomMessageHandler('rc-home-atlas', receive);
  else document.addEventListener('DOMContentLoaded', () => window.Shiny && window.Shiny.addCustomMessageHandler('rc-home-atlas', receive));
})();
