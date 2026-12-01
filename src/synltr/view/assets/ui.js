/* synltr view, the page: loading, controls, panels, pointer and keys, the address bar, export. The data and the
   drawing are core.js's (SynCore). */
(function () {
  "use strict";
  const C = window.SynCore;
  const $ = (id) => document.getElementById(id);
  const meta = JSON.parse($("synltr-meta").textContent);
  const MIN_SPAN = 40;
  const PREFS = "synltr-view-prefs";
  const FILTER_KEYS = Object.keys(C.DEFAULT_FILTERS);

  const S = {
    ds: null, g: 0, view: { seq: 0, from: 0, to: 1 }, order: [], hidden: new Set(), rows: [], sel: -1,
    filt: null, col: null, gutter: 90, width: 800, themeName: "light", ramps: null, hiddenTracks: [],
    settings: Object.assign({}, C.DEFAULT_SETTINGS,
      { rowMode: "composition", shadeTier: false, letters: true, rowH: 0, binPx: 0, theme: "auto" }),
    filters: clone(C.DEFAULT_FILTERS),
    famCount: null,
  };

  function clone(o) {
    return JSON.parse(JSON.stringify(o));
  }

  function esc(s) {
    return String(s).replace(/[&<>"]/g, (c) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[c]);
  }

  const fmt = C.group3;

  // ------------------------------------------------------------------ data files

  const store = new C.Store((name) => new Promise((resolve, reject) => {
    if (meta.inline) {
      reject(new Error("data file " + name + " is missing from this page"));
      return;
    }
    const s = document.createElement("script");
    s.src = "data/" + name + ".js";
    s.onload = () => {
      s.remove();
      resolve();
    };
    s.onerror = () => {
      s.remove();
      reject(new Error("cannot load data/" + name + ".js: keep the data folder next to index.html"));
    };
    document.head.appendChild(s);
  }));
  window.__synltr.sink = (n, d) => store.put(n, d);
  for (const [n, d] of window.__synltr.q) store.put(n, d);
  window.__synltr.q = [];

  // ------------------------------------------------------------------ preferences and theme

  function loadPrefs() {
    try {
      const p = JSON.parse(localStorage.getItem(PREFS) || "{}");
      for (const k of ["rowMode", "shadeTier", "letters", "rowH", "binPx", "theme"]) if (k in p) S.settings[k] = p[k];
      if (p.side) $("side").hidden = false;
    } catch (e) { /* no storage: defaults */ }
  }

  function savePrefs() {
    try {
      const p = {};
      for (const k of ["rowMode", "shadeTier", "letters", "rowH", "binPx", "theme"]) p[k] = S.settings[k];
      p.side = !$("side").hidden;
      localStorage.setItem(PREFS, JSON.stringify(p));
    } catch (e) { /* no storage */ }
  }

  function applyTheme() {
    const pref = S.settings.theme;
    const dark = pref === "dark" ||
      (pref === "auto" && window.matchMedia && window.matchMedia("(prefers-color-scheme: dark)").matches);
    S.themeName = dark ? "dark" : "light";
    document.documentElement.dataset.theme = S.themeName;
    S.ramps = C.ramps(C.THEMES[S.themeName]);
    S.legendKey = null;
  }

  // ------------------------------------------------------------------ start

  function overlay(msg, error) {
    const o = $("overlay");
    o.hidden = false;
    $("overlay-msg").innerHTML = error ? '<div class="err">' + esc(msg) + "</div>" : esc(msg);
  }

  async function init() {
    loadPrefs();
    applyTheme();
    $("runtitle").textContent = meta.title;
    $("runtitle").title = meta.run;
    try {
      overlay("Reading " + fmt(meta.n) + " loci of " + meta.genomes.length + " genomes…");
      const loci = await store.get("loci");
      S.ds = new C.Dataset(meta, loci, store);
    } catch (e) {
      overlay(String(e.message || e), true);
      return;
    }
    const ds = S.ds;
    S.order = ds.labels.map((_, g) => g);
    S.gutter = Math.min(180, Math.max(76, Math.max(...ds.labels.map((l) => l.length), 6) * 7 + 24));
    S.famCount = new Uint32Array(ds.words.family.length);
    for (let i = 0; i < ds.n; i++) S.famCount[ds.family[i]]++;
    if (ds.name) {
      S.nameCount = new Uint32Array(ds.words.name.length);
      for (let i = 0; i < ds.n; i++) S.nameCount[ds.name[i]]++;
    }
    if (!readHash()) defaultView();
    buildToolbar();
    buildFilters();
    buildGenomes();
    buildDisplay();
    refilter();
    $("overlay").hidden = true;
    resize();
    window.addEventListener("resize", resize);
    window.addEventListener("popstate", () => {
      readHash();
      syncControls();
      buildFilters();
      refilter();
      if (S.sel >= 0) openDetails(S.sel);
      else $("details").hidden = true;
      requestAnimationFrame(resize);
    });
    if (window.matchMedia) {
      window.matchMedia("(prefers-color-scheme: dark)").addEventListener("change", () => {
        applyTheme();
        draw();
      });
    }
    $("about").textContent = meta.program + " · run " + meta.run + " · " + fmt(ds.n) + " loci · " + ds.G +
      " genomes";
    if (S.sel >= 0) openDetails(S.sel);
  }

  function defaultView() {
    const genome = S.ds.genomes[S.g];
    S.view = { seq: 0, from: 0, to: genome.lengths[0] || 1 };
  }

  // ------------------------------------------------------------------ drawing

  let raf = 0;

  function draw() {
    if (!raf) raf = requestAnimationFrame(() => {
      raf = 0;
      paint();
    });
  }

  /* Row height: the setting, or (0, auto) what fills the window, 10 to 22 px. */
  function rowH() {
    if (S.settings.rowH) return S.settings.rowH;
    const avail = $("bodywrap").clientHeight - 6;
    return Math.max(10, Math.min(22, Math.floor(avail / Math.max(1, S.rows.length))));
  }

  function scene() {
    return { ds: S.ds, filt: S.filt, g: S.g, rows: S.rows, view: S.view, width: S.width, gutter: S.gutter,
      rowH: S.rowH || rowH(), theme: C.THEMES[S.themeName], ramps: S.ramps, settings: S.settings, sel: S.sel,
      onload: draw, hiddenTracks: S.hiddenTracks };
  }

  function sizeCanvas(c, w, h, dpr) {
    const W = Math.round(w * dpr), H = Math.round(h * dpr);
    if (c.width !== W) c.width = W;
    if (c.height !== H) c.height = H;
    c.style.width = w + "px";
    c.style.height = h + "px";
  }

  function paint() {
    if (!S.ds || !S.filt) return;
    S.rowH = rowH();
    const sc = scene(), th = sc.theme;
    const L = C.layout(S.ds, sc);
    const dpr = window.devicePixelRatio || 1;
    const head = $("head"), body = $("body");
    sizeCanvas(head, S.width, L.head, dpr);
    sizeCanvas(body, S.width, L.body, dpr);
    const hc = head.getContext("2d"), bc = body.getContext("2d");
    for (const [ctx, h] of [[hc, L.head], [bc, L.body]]) {
      ctx.setTransform(dpr, 0, 0, dpr, 0, 0);
      ctx.fillStyle = th.bg;
      ctx.fillRect(0, 0, S.width, h);
    }
    // timings in the browser's performance panel (synltr:collect, synltr:head, synltr:body)
    const t0 = performance.now();
    const col0 = C.collect(S.ds, S.filt, S.g, S.view, Math.max(1, Math.floor(sc.width - sc.gutter)), draw);
    const t1 = performance.now();
    const col = C.render(new C.CanvasPainter(hc), sc, "head", col0);
    const t2 = performance.now();
    C.render(new C.CanvasPainter(bc), sc, "body", col);
    const t3 = performance.now();
    if (performance.measure) {
      performance.measure("synltr:collect", { start: t0, end: t1 });
      performance.measure("synltr:head", { start: t1, end: t2 });
      performance.measure("synltr:body", { start: t2, end: t3 });
    }
    S.col = col;
    updateLegend(sc, col);
    updateStatus();
    const fails = S.ds.failures();
    if (fails.length > (S.failsShown || 0)) {
      S.failsShown = fails.length;
      flash("cannot read " + fails[fails.length - 1]);
    }
    scheduleHash();
    if (!$("side").hidden && !$("tab-summary").hidden) {
      clearTimeout(S.sumTimer);
      S.sumTimer = setTimeout(updateSummary, 250);
    }
  }

  function resize() {
    S.width = Math.max(320, $("bodywrap").clientWidth);
    draw();
  }

  function updateLegend(sc, col) {
    const micro = col.micro, bp = col.bins ? col.bins.binPx : 1;
    const key = [micro, bp, S.settings.rowMode, S.themeName, S.g].join("|");
    if (key === S.legendKey) return;
    S.legendKey = key;
    const items = C.legendItems(sc, micro);
    $("legend").innerHTML = items.map((it) => {
      if (it.sep) return '<span class="sep"></span>';
      if (it.ramp) return '<span class="item">' + esc(it.left) + ' <span class="ramp" style="background:linear-gradient(90deg,' +
        it.ramp.join(",") + ')"></span> ' + esc(it.right) + "</span>";
      return '<span class="item"><span class="chip" style="background:' + it.color + '"></span>' + esc(it.label) +
        "</span>";
    }).join("") + '<span class="item">' + (micro ? "rows: state per locus"
      : "rows: loci per " + (bp > 1 ? bp + " pixels" : "pixel")) + "</span>";
  }

  let flashTimer = 0;

  function flash(msg) {
    $("status-left").textContent = msg;
    clearTimeout(flashTimer);
    flashTimer = setTimeout(() => {
      flashTimer = 0;
      updateStatus();
    }, 4000);
  }

  function regionText() {
    const genome = S.ds.genomes[S.g], v = S.view;
    if (v.seq < 0) return S.ds.labels[S.g] + " all sequences";
    return S.ds.labels[S.g] + " " + genome.seqids[v.seq] + ":" + fmt(Math.floor(v.from) + 1) + "-" +
      fmt(Math.ceil(v.to));
  }

  function updateStatus() {
    if (flashTimer) return;
    const col = S.col;
    let left = regionText() + " · " + C.fmtSpan(S.view.to - S.view.from);
    if (col) left += " · " + fmt(col.count) + " loci in view" + (col.pending ? " (loading…)" : "");
    $("status-left").textContent = left;
    $("status-right").textContent = fmt(S.filt.pass) + " of " + fmt(S.ds.n) + " loci pass the filters";
  }

  // ------------------------------------------------------------------ the address bar

  let hashTimer = 0;

  function hashNow() {
    const ds = S.ds, genome = ds.genomes[S.g], v = S.view;
    const p = new URLSearchParams();
    p.set("g", ds.labels[S.g]);
    p.set("loc", (v.seq < 0 ? "all" : genome.seqids[v.seq]) + ":" + (Math.floor(v.from) + 1) + "-" + Math.ceil(v.to));
    if (S.sel >= 0) p.set("sel", ds.lid(S.sel));
    const f = {};
    for (const k of FILTER_KEYS)
      if (JSON.stringify(S.filters[k]) !== JSON.stringify(C.DEFAULT_FILTERS[k])) f[k] = S.filters[k];
    if (S.settings.minTier) f.minTier = S.settings.minTier;
    if (S.settings.inferredAbsent) f.inferredAbsent = true;
    if (Object.keys(f).length) p.set("f", JSON.stringify(f));
    if (S.hidden.size) p.set("hide", [...S.hidden].map((g) => ds.labels[g]).join(","));
    if (S.order.some((g, j) => g !== j)) p.set("order", S.order.map((g) => ds.labels[g]).join(","));
    return "#" + p.toString();
  }

  function scheduleHash() {
    clearTimeout(hashTimer);
    hashTimer = setTimeout(() => {
      const h = hashNow();
      if (h !== location.hash) history.replaceState(null, "", h);
    }, 300);
  }

  function pushHash() {
    clearTimeout(hashTimer);
    const h = hashNow();
    if (h !== location.hash) history.pushState(null, "", h);
  }

  function readHash() {
    const h = location.hash.slice(1);
    if (!h) return false;
    const ds = S.ds, p = new URLSearchParams(h);
    const labelsOf = (txt) => (txt || "").split(",").map((l) => ds.labels.indexOf(l)).filter((g) => g >= 0);
    const order = labelsOf(p.get("order"));
    S.order = order.length === ds.G && new Set(order).size === ds.G ? order : ds.labels.map((_, g) => g);
    S.hidden = new Set(labelsOf(p.get("hide")));
    S.filters = clone(C.DEFAULT_FILTERS);
    S.settings.minTier = 0;
    S.settings.inferredAbsent = false;
    try {
      const f = JSON.parse(p.get("f") || "{}");
      for (const k of FILTER_KEYS) if (k in f) S.filters[k] = f[k];
      if (f.minTier) S.settings.minTier = f.minTier;
      if (f.inferredAbsent) S.settings.inferredAbsent = true;
    } catch (e) { /* a mangled link: no filters */ }
    const g = ds.labels.indexOf(p.get("g"));
    S.g = g >= 0 ? g : 0;
    const loc = p.get("loc") || "";
    const all = /^all:(\d+)-(\d+)$/.exec(loc);
    const genome = ds.genomes[S.g];
    if (all) S.view = { seq: -1, from: +all[1] - 1, to: +all[2] };
    else {
      const q = loc ? C.parseQuery(loc, ds, S.g) : null;
      if (q && q.kind === "region" && q.seq >= 0) S.view = { seq: q.seq, from: q.from, to: q.to };
      else S.view = { seq: 0, from: 0, to: genome.lengths[0] };
    }
    clampView();
    S.sel = p.has("sel") ? ds.findLid(p.get("sel")) : -1;
    return true;
  }

  // ------------------------------------------------------------------ the view

  function seqLength() {
    const genome = S.ds.genomes[S.g];
    if (!genome.seqids.length) return 1;  // a genome where no locus has a position
    return S.view.seq < 0 ? genome.total : genome.lengths[S.view.seq];
  }

  function clampView() {
    const len = Math.max(1, seqLength());
    let span = Math.min(len, Math.max(Math.min(MIN_SPAN, len), S.view.to - S.view.from));
    let from = Math.min(Math.max(0, S.view.from), len - span);
    if (!(span > 0)) span = len;
    if (!Number.isFinite(from)) from = 0;
    S.view.from = from;
    S.view.to = from + span;
  }

  function setView(from, to) {
    S.view.from = from;
    S.view.to = to;
    clampView();
    draw();
  }

  function plotW() {
    return Math.max(1, Math.floor(S.width - S.gutter));
  }

  function zoomAt(factor, xp) {
    const v = S.view, W = plotW();
    xp = xp === undefined ? W / 2 : xp;
    const pos = v.from + (xp / W) * (v.to - v.from);
    const span = (v.to - v.from) * factor;
    const from = pos - (xp / W) * span;
    setView(from, from + span);
  }

  function pan(fraction) {
    const span = S.view.to - S.view.from;
    setView(S.view.from + span * fraction, S.view.to + span * fraction);
  }

  function setSeq(seq) {
    S.view.seq = seq;
    S.view.from = 0;
    S.view.to = seqLength();
    $("seq").value = String(seq);
    draw();
    pushHash();
  }

  /* The position (sequence, 1-based base) under plot pixel xp. */
  function positionAt(xp) {
    const genome = S.ds.genomes[S.g], v = S.view;
    const len = seqLength();
    const pos = Math.min(Math.max(0, v.from + (xp / plotW()) * (v.to - v.from)), Math.max(0, len - 1e-6));
    if (v.seq >= 0) return { seq: v.seq, bp: Math.floor(pos) + 1 };
    const n = genome.seqids.length;
    const s = Math.min(n - 1, Math.max(0, C.upperBound(genome.offset, pos, 0, genome.offset.length) - 1));
    return { seq: s, bp: Math.floor(pos - genome.offset[s]) + 1 };
  }

  /* "seq:a-b", or "seqA:a - seqB:b" across a sequence boundary (All view). */
  function rangeText(a, b) {
    const ids = S.ds.genomes[S.g].seqids;
    if (a.seq === b.seq) return ids[a.seq] + ":" + fmt(a.bp) + "-" + fmt(Math.max(a.bp, b.bp));
    return ids[a.seq] + ":" + fmt(a.bp) + " - " + ids[b.seq] + ":" + fmt(b.bp);
  }

  function refilter() {
    const ds = S.ds;
    S.rows = S.order.filter((g) => !S.hidden.has(g));
    S.filt = C.applyFilters(ds, S.settings, S.filters, S.rows, S.g);
    const el = $("passcount");
    if (el) el.textContent = fmt(S.filt.pass) + " of " + fmt(ds.n) + " loci pass";
    S.legendKey = null;
    draw();
  }

  /* The locus nearest the middle of the view, of those drawn; -1 if none. */
  function middleLocus() {
    const col = S.col;
    if (!col || !col.count) return -1;
    const mid = plotW() / 2;
    let best = -1, d = Infinity;
    for (let j = 0; j < col.count; j++) {
      const e = Math.abs((col.x0[j] + col.x1[j]) / 2 - mid);
      if (e < d) {
        d = e;
        best = col.i[j];
      }
    }
    return best;
  }

  /* Follow genome g's coordinates, at the same locus when it has one there. */
  async function switchBackbone(g) {
    if (g === S.g) return;
    const ds = S.ds, span = S.view.to - S.view.from;
    const anchor = S.sel >= 0 ? S.sel : middleLocus();
    const oldSeqName = S.view.seq >= 0 ? ds.genomes[S.g].seqids[S.view.seq] : null;
    const c = anchor >= 0 ? await ds.coords(anchor, g) : null;
    const all = S.view.seq < 0;
    S.g = g;
    fillSeqs();
    const genome = ds.genomes[g];
    if (c) {
      const mid = (all ? genome.offset[c.seq] : 0) + (c.start - 1 + c.end) / 2;
      S.view = { seq: all ? -1 : c.seq, from: mid - span / 2, to: mid + span / 2 };
    } else {
      const s = oldSeqName !== null ? genome.seqIndex.get(oldSeqName) : undefined;
      S.view = { seq: all ? -1 : s === undefined ? 0 : s, from: 0, to: Infinity };
      if (anchor >= 0) flash(ds.lid(anchor) + " has no position in " + ds.labels[g]);
      else if (!genome.seqids.length) flash("no locus has a position in " + ds.labels[g]);
    }
    clampView();
    syncControls();
    refilter();
    pushHash();
  }

  /* Centre locus i in genome g (switching the backbone if g differs) and select it. how: "keep" the zoom when it
     shows the locus well, else (or "zoom") zoom to three times the locus. */
  async function goToLocus(i, g, how) {
    const ds = S.ds;
    g = g === undefined ? S.g : g;
    const c = await ds.coords(i, g);
    if (!c) {
      flash(ds.lid(i) + " has no position in " + ds.labels[g]);
      return false;
    }
    const len = c.end - c.start + 1;
    let span = S.view.to - S.view.from;
    const zoom = Math.max(len * 3, 2000);
    if (how === "zoom" || span < len * 1.2 || span > Math.max(len * 200, 5e5)) span = zoom;
    if (g !== S.g) {
      S.g = g;
      fillSeqs();
      refilter();
    }
    const mid = (c.start - 1 + c.end) / 2;
    S.view = { seq: c.seq, from: mid - span / 2, to: mid + span / 2 };
    clampView();
    select(i);
    syncControls();
    pushHash();
    return true;
  }

  function select(i) {
    S.sel = i;
    if (i >= 0) openDetails(i);
    else $("details").hidden = true;
    draw();
    scheduleHash();
    requestAnimationFrame(resize);
  }

  /* The next (dir 1) or previous (-1) locus along the backbone that passes the filters, from the selected locus
     or the middle of the view. */
  async function step(dir) {
    const ds = S.ds, g = S.g, genome = ds.genomes[g], mask = S.filt.mask;
    if (!genome.seqids.length) return flash("no locus has a position in " + ds.labels[g]);
    let seq, r = null;
    const cur = S.sel >= 0 ? await ds.coords(S.sel, g) : null;
    let ch;
    if (cur) {
      seq = cur.seq;
      ch = await ds.chunk("g", g, genome.chunkOfSeq[seq]);
      r = ch.rowOf(S.sel) + dir;
    } else {
      const p = positionAt(plotW() / 2);
      seq = p.seq;
      ch = await ds.chunk("g", g, genome.chunkOfSeq[seq]);
      const a = ch.offsets[seq - ch.seq0], b = ch.offsets[seq - ch.seq0 + 1];
      r = C.lowerBound(ch.start, p.bp, a, b) - (dir < 0 ? 1 : 0);
    }
    for (let guard = 0; guard <= genome.seqids.length; guard++) {
      const a = ch.offsets[seq - ch.seq0], b = ch.offsets[seq - ch.seq0 + 1];
      if (r === null) r = dir > 0 ? a : b - 1;
      for (; r >= a && r < b; r += dir) {
        if (mask[ch.locus[r]]) {
          await goToLocus(ch.locus[r], g, "keep");
          return;
        }
      }
      seq += dir;
      if (seq < 0 || seq >= genome.seqids.length) break;
      ch = await ds.chunk("g", g, genome.chunkOfSeq[seq]);
      r = null;
    }
    flash("no " + (dir > 0 ? "further" : "earlier") + " locus passes the filters in " + ds.labels[g]);
  }

  // ------------------------------------------------------------------ search

  async function search(text) {
    $("hits").hidden = true;
    const ds = S.ds;
    const q = C.parseQuery(text, ds, S.g);
    if (!q) return;
    if (q.kind === "error") return flash(q.message);
    if (q.kind === "region") {
      if (q.g !== S.g) {
        S.g = q.g;
        fillSeqs();
        refilter();
      }
      S.view = { seq: q.seq, from: q.from, to: q.to };
      clampView();
      syncControls();
      draw();
      pushHash();
      return;
    }
    if (q.kind === "locus") {
      if (!(await goToLocus(q.i, S.g, "zoom"))) {
        const g = ds.labels.findIndex((_, gg) => ds.where[q.i * ds.G + gg]);
        if (g >= 0) await goToLocus(q.i, g, "zoom");
      }
      return;
    }
    const el = /^([^|\s]+)\|(.+):(\d+)-(\d+)$/.exec(q.text);
    if (el && ds.labels.includes(el[1])) return findElement(ds.labels.indexOf(el[1]), el[2], +el[3], +el[4]);
    familyHits(q.text);
  }

  async function findElement(g, seqid, start, end) {
    const ds = S.ds, genome = ds.genomes[g];
    const s = genome.seqIndex.get(seqid);
    if (s === undefined) return flash(ds.labels[g] + " has no sequence " + seqid);
    const ch = await ds.chunk("g", g, genome.chunkOfSeq[s]);
    const [lo, hi] = ch.rowsIn(s, start, end);
    for (let r = lo; r < hi; r++) {
      if (ch.start[r] === start && ch.start[r] + ch.len[r] - 1 === end) return goToLocus(ch.locus[r], g, "zoom");
    }
    flash("no locus of " + ds.labels[g] + " at " + seqid + ":" + fmt(start) + "-" + fmt(end));
  }

  function familyHits(text) {
    const ds = S.ds, low = text.toLowerCase();
    const hits = [];
    let total = 0;
    for (const [kind, counts] of [["name", S.nameCount], ["family", S.famCount]]) {
      if (!counts) continue;
      const words = ds.words[kind];
      for (let j = 1; j < words.length; j++) {
        if (words[j] !== "." && words[j].toLowerCase().includes(low)) {
          hits.push([words[j], counts[j], kind]);
          total += counts[j];
        }
      }
    }
    if (!hits.length) return flash("nothing matches “" + text + "”: try a region (chr1:1-1M), a lid or a family");
    hits.sort((a, b) => (b[0].toLowerCase() === low) - (a[0].toLowerCase() === low) || b[1] - a[1]);
    const box = $("hits");
    const rect = $("search").getBoundingClientRect();
    box.style.left = rect.left + "px";
    box.style.top = rect.bottom + 4 + "px";
    const what = ds.name ? "names and families" : "families";
    const rows = ['<button data-f="' + esc(text) + '">All ' + what + " containing “" + esc(text) + "” · " + fmt(total) +
      " loci</button>"];
    for (const [word, count, kind] of hits.slice(0, 40))
      rows.push('<button data-f="/^' + esc(reEscape(word)) + '$/">' + esc(word) + " · " + fmt(count) + " loci" +
        (ds.name ? ' <span class="muted">' + kind + "</span>" : "") + "</button>");
    if (hits.length > 40) rows.push('<span class="note muted">… ' + (hits.length - 40) + " more</span>");
    box.innerHTML = rows.join("");
    box.hidden = false;
    box.querySelectorAll("button").forEach((b) => b.addEventListener("click", () => {
      box.hidden = true;
      S.filters.family = b.dataset.f;
      buildFilters();
      refilter();
      S.sel = -1;
      $("details").hidden = true;
      flash("family filter “" + b.dataset.f + "”: " + fmt(S.filt.pass) + " loci; ▶ steps through them");
      pushHash();
    }));
  }

  function reEscape(s) {
    return s.replace(/[.*+?^${}()|[\]\\/]/g, "\\$&");
  }

  // ------------------------------------------------------------------ toolbar

  function fillSeqs() {
    const genome = S.ds.genomes[S.g];
    const sel = $("seq");
    const opts = ['<option value="-1">All sequences</option>'];
    genome.seqids.forEach((s, j) => opts.push('<option value="' + j + '">' + esc(s) + " (" +
      C.fmtSpan(genome.lengths[j]) + ")</option>"));
    sel.innerHTML = opts.join("");
    sel.value = String(S.view.seq);
  }

  function syncControls() {
    $("genome").value = String(S.g);
    fillSeqs();
    $("seq").value = String(S.view.seq);
    buildGenomes();
  }

  function buildToolbar() {
    const ds = S.ds;
    $("genome").innerHTML = ds.labels.map((l, g) => '<option value="' + g + '">' + esc(l) + "</option>").join("");
    $("genome").value = String(S.g);
    $("genome").addEventListener("change", (e) => switchBackbone(+e.target.value));
    fillSeqs();
    $("seq").addEventListener("change", (e) => setSeq(+e.target.value));
    $("searchform").addEventListener("submit", (e) => {
      e.preventDefault();
      search($("search").value);
    });
    $("zoomin").addEventListener("click", () => zoomAt(0.5));
    $("zoomout").addEventListener("click", () => zoomAt(2));
    $("whole").addEventListener("click", () => setSeq(S.view.seq));
    $("prev").addEventListener("click", () => step(-1));
    $("next").addEventListener("click", () => step(1));
    $("sidebtn").addEventListener("click", () => {
      $("side").hidden = !$("side").hidden;
      $("sidebtn").setAttribute("aria-pressed", String(!$("side").hidden));
      savePrefs();
      requestAnimationFrame(resize);
    });
    $("sidebtn").setAttribute("aria-pressed", String(!$("side").hidden));
    $("exportbtn").addEventListener("click", (e) => {
      e.stopPropagation();
      $("exportmenu").hidden = !$("exportmenu").hidden;
    });
    $("exportmenu").querySelectorAll("button").forEach((b) => b.addEventListener("click", () => {
      $("exportmenu").hidden = true;
      exportAs(b.dataset.x);
    }));
    document.addEventListener("click", (e) => {
      if (!$("exportmenu").contains(e.target)) $("exportmenu").hidden = true;
      if (!$("hits").contains(e.target) && e.target !== $("search")) $("hits").hidden = true;
    });
    $("helpbtn").addEventListener("click", () => ($("help").hidden = false));
    $("helpclose").addEventListener("click", () => ($("help").hidden = true));
    $("help").addEventListener("click", (e) => {
      if (e.target === $("help")) $("help").hidden = true;
    });
    document.querySelectorAll("#tabs button").forEach((b) => b.addEventListener("click", () => {
      document.querySelectorAll("#tabs button").forEach((x) => x.classList.toggle("on", x === b));
      for (const t of ["filters", "genomes", "summary", "display"]) $("tab-" + t).hidden = t !== b.dataset.tab;
      if (b.dataset.tab === "summary") updateSummary();
    }));
    attachPointer($("head"), "head");
    attachPointer($("body"), "body");
    document.addEventListener("keydown", onKey);
    acceptDrops();
  }

  // ------------------------------------------------------------------ side panel: filters

  function wordCounts(kind) {
    const ds = S.ds, codes = ds[kind === "flags" ? "lflags" : kind];
    const n = new Uint32Array(ds.words[kind].length);
    for (let i = 0; i < ds.n; i++) n[codes[i]]++;
    return n;
  }

  function checkList(kind, label) {
    const ds = S.ds, words = ds.words[kind], counts = wordCounts(kind);
    const keep = S.filters[kind];
    const order = words.map((_, j) => j).filter((j) => counts[j] > 0).sort((a, b) => counts[b] - counts[a]);
    if (order.length < 2) return "";
    return "<h4>" + label + '</h4><div class="btns"><button data-all="' + kind + '">all</button><button data-none="' +
      kind + '">none</button></div><div class="checks" data-kind="' + kind + '">' + order.map((j) =>
      '<label><input type="checkbox" value="' + j + '"' + (!keep || keep.includes(j) ? " checked" : "") +
      '><span class="name">' + esc(j === 0 ? "(none)" : words[j]) + '</span><span class="n">' + fmt(counts[j]) +
      "</span></label>").join("") + "</div>";
  }

  function flagWords() {
    const ds = S.ds, counts = wordCounts("flags"), out = new Map();
    ds.words.flags.forEach((w, j) => {
      if (!counts[j] || w === ".") return;
      for (const f of w.split(",")) out.set(f, (out.get(f) || 0) + counts[j]);
    });
    return out;
  }

  function buildFilters() {
    const ds = S.ds, el = $("tab-filters");
    let f = S.filters;
    const shown = S.order.filter((g) => !S.hidden.has(g)).length;
    const hasA = ds.used.includes("A");
    const flags = flagWords();
    el.innerHTML =
      '<div class="row2"><b id="passcount"></b><span class="spacer"></span><button id="freset">Reset</button></div>' +
      "<h4>Calls</h4>" +
      '<label>Lowest tier <select id="f-tier"><option value="0">any</option><option value="1">low</option>' +
      '<option value="2">medium</option><option value="3">high</option></select></label>' +
      (hasA ? '<label><input type="checkbox" id="f-ainf"> count inferred absences (A) as absent</label>' : "") +
      '<p class="note">Calls below the tier count as missing; a genome\'s own annotated copy always passes.</p>' +
      "<h4>Carried by</h4>" +
      '<div class="row2"><input type="number" id="f-cmin" min="0" placeholder="min"> to ' +
      '<input type="number" id="f-cmax" min="0" placeholder="max"></div>' +
      '<p class="note">genomes, of the ' + shown + " shown</p>" +
      '<label><input type="checkbox" id="f-poly"> polymorphic: some carry it, some lack it</label>' +
      '<label>Backbone <select id="f-bb"><option value="any">any</option><option value="present">carries it</option>' +
      '<option value="absent">lacks it (empty site)</option><option value="missing">missing or unresolved</option>' +
      "</select></label>" +
      "<h4>" + (ds.name ? "Family or name" : "Family") + "</h4>" +
      '<input type="text" id="f-fam" placeholder="text, or /regular expression/" spellcheck="false" style="width:100%">' +
      checkList("superfamily", "Superfamily") + checkList("clade", "Clade") +
      "<h4>Length (bp)</h4>" +
      '<div class="row2"><input type="number" id="f-lmin" min="0" placeholder="min"> to ' +
      '<input type="number" id="f-lmax" min="0" placeholder="max"></div>' +
      (flags.size ? "<h4>Hide loci flagged</h4>" + [...flags].map(([w, n]) =>
        '<label title="' + esc(meta.flags[w] || "") + '"><input type="checkbox" class="f-flag" value="' + esc(w) + '"' +
        (f.excludeFlags.includes(w) ? " checked" : "") + "> " + esc(w) + ' <span class="muted">' + fmt(n) +
        "</span></label>").join("") : "");
    $("f-tier").value = String(S.settings.minTier || 0);
    if (hasA) $("f-ainf").checked = !!S.settings.inferredAbsent;
    $("f-cmin").value = f.carriersMin ?? "";
    $("f-cmax").value = f.carriersMax ?? "";
    $("f-poly").checked = !!f.polymorphic;
    $("f-bb").value = f.backbone;
    $("f-fam").value = f.family || "";
    $("f-lmin").value = f.lenMin ?? "";
    $("f-lmax").value = f.lenMax ?? "";
    const changed = () => {
      refilter();
      scheduleHash();
    };
    // handlers below change S.filters as it is when they run (a link read later may have replaced it)
    const live = (fn) => (e) => {
      f = S.filters;
      fn(e);
    };
    const numberOf = (id) => {
      const v = $(id).value.trim();
      return v === "" ? null : Number(v);
    };
    $("freset").addEventListener("click", () => {
      S.filters = clone(C.DEFAULT_FILTERS);
      S.settings.minTier = 0;
      S.settings.inferredAbsent = false;
      buildFilters();
      changed();
    });
    $("f-tier").addEventListener("change", (e) => {
      S.settings.minTier = +e.target.value;
      changed();
    });
    if (hasA) $("f-ainf").addEventListener("change", (e) => {
      S.settings.inferredAbsent = e.target.checked;
      changed();
    });
    for (const [id, key] of [["f-cmin", "carriersMin"], ["f-cmax", "carriersMax"], ["f-lmin", "lenMin"],
      ["f-lmax", "lenMax"]]) {
      $(id).addEventListener("change", live(() => {
        f[key] = numberOf(id);
        changed();
      }));
    }
    $("f-poly").addEventListener("change", live((e) => {
      f.polymorphic = e.target.checked;
      changed();
    }));
    $("f-bb").addEventListener("change", live((e) => {
      f.backbone = e.target.value;
      changed();
    }));
    let famTimer = 0;
    $("f-fam").addEventListener("input", (e) => {
      clearTimeout(famTimer);
      famTimer = setTimeout(live(() => {
        f.family = e.target.value;
        changed();
      }), 250);
    });
    el.querySelectorAll(".checks").forEach((box) => {
      const kind = box.dataset.kind;
      box.addEventListener("change", live(() => {
        const on = [...box.querySelectorAll("input")].filter((x) => x.checked).map((x) => +x.value);
        f[kind] = on.length === box.querySelectorAll("input").length ? null : on;
        changed();
      }));
    });
    el.querySelectorAll("[data-all],[data-none]").forEach((b) => b.addEventListener("click", live(() => {
      const kind = b.dataset.all || b.dataset.none;
      f[kind] = b.dataset.all ? null : [];
      buildFilters();
      changed();
    })));
    el.querySelectorAll(".f-flag").forEach((x) => x.addEventListener("change", live(() => {
      f.excludeFlags = [...el.querySelectorAll(".f-flag")].filter((y) => y.checked).map((y) => y.value);
      changed();
    })));
    if (S.filt) $("passcount").textContent = fmt(S.filt.pass) + " of " + fmt(ds.n) + " loci pass";
  }

  // ------------------------------------------------------------------ side panel: genomes

  function buildGenomes() {
    const ds = S.ds, el = $("tab-genomes");
    el.innerHTML =
      '<div class="btns"><button id="gshow">show all</button><button id="gname">sort by name</button>' +
      '<button id="gsim">sort by likeness to backbone</button><button id="gsel">sort by state at selected locus</button>' +
      '<button id="greset">sheet order</button></div>' +
      '<p class="note">Drag to reorder; untick to hide (hidden genomes leave the counts). ◆ makes a genome the ' +
      'backbone. Likeness: the share of the loci in view that a genome calls as the backbone does.</p>' +
      '<ul id="genome-list">' + S.order.map((g) => {
        const grp = ds.genomes[g].group;
        return '<li draggable="true" data-g="' + g + '"><input type="checkbox"' + (S.hidden.has(g) ? "" : " checked") +
          ' title="show this genome"><span class="lab">' + esc(ds.labels[g]) + "</span>" +
          (grp ? '<span class="grp">' + esc(grp) + "</span>" : "") + '<button class="bb' + (g === S.g ? " on" : "") +
          '" title="follow this genome\'s coordinates">◆</button></li>';
      }).join("") + "</ul>";
    const list = $("genome-list");
    list.querySelectorAll("li").forEach((li) => {
      const g = +li.dataset.g;
      li.querySelector("input").addEventListener("change", (e) => {
        if (e.target.checked) S.hidden.delete(g);
        else S.hidden.add(g);
        refilter();
        buildFilters();
        scheduleHash();
      });
      li.querySelector(".bb").addEventListener("click", () => switchBackbone(g));
      li.addEventListener("dragstart", (e) => {
        e.dataTransfer.setData("text/plain", String(g));
        e.dataTransfer.effectAllowed = "move";
      });
      li.addEventListener("dragover", (e) => {
        e.preventDefault();
        li.classList.add("drop");
      });
      li.addEventListener("dragleave", () => li.classList.remove("drop"));
      li.addEventListener("drop", (e) => {
        e.preventDefault();
        li.classList.remove("drop");
        const from = +e.dataTransfer.getData("text/plain");
        if (from === g) return;
        S.order = S.order.filter((x) => x !== from);
        S.order.splice(S.order.indexOf(g), 0, from);
        reorder();
      });
    });
    $("gshow").addEventListener("click", () => {
      S.hidden.clear();
      reorder();
      buildFilters();
    });
    $("gname").addEventListener("click", () => {
      S.order.sort((a, b) => ds.labels[a].localeCompare(ds.labels[b], undefined, { numeric: true }));
      reorder();
    });
    $("greset").addEventListener("click", () => {
      S.order = ds.labels.map((_, g) => g);
      reorder();
    });
    $("gsim").addEventListener("click", () => {
      const sim = likeness();
      S.order.sort((a, b) => (b === S.g) - (a === S.g) || sim[b] - sim[a]);
      reorder();
    });
    $("gsel").addEventListener("click", () => {
      if (S.sel < 0) return flash("select a locus first (click it)");
      const key = (g) => ds.state(S.sel, g) || 99;
      S.order.sort((a, b) => key(a) - key(b));
      reorder();
    });
  }

  function reorder() {
    buildGenomes();
    refilter();
    pushHash();
  }

  /* Per genome, the share of the loci in view it calls as the backbone does (both resolved); -1 without any. */
  function likeness() {
    const ds = S.ds, col = S.col, lut = S.filt.lut, G = ds.G;
    const same = new Float64Array(G), both = new Float64Array(G);
    if (col) {
      for (let j = 0; j < col.count; j++) {
        const base = col.i[j] * G;
        const cb = lut[ds.st[base + S.g]];
        if (cb === C.MISSING) continue;
        for (let g = 0; g < G; g++) {
          const c = lut[ds.st[base + g]];
          if (c === C.MISSING) continue;
          both[g]++;
          if (c === cb) same[g]++;
        }
      }
    }
    return Array.from(same, (s, g) => (both[g] ? s / both[g] : -1));
  }

  // ------------------------------------------------------------------ side panel: summary of the view

  /* The loci in view that pass the filters, summed: how many shown genomes carry each (the insertion frequency
     spectrum), each genome's present, absent and missing counts and how many differ from the backbone, and the
     superfamilies. */
  function updateSummary() {
    const ds = S.ds, col = S.col, el = $("tab-summary");
    if (!ds || !col) return;
    const lut = S.filt.lut, G = ds.G, R = S.rows.length;
    const sfs = new Uint32Array(R + 1);
    const per = S.rows.map(() => [0, 0, 0, 0, 0]);  // present, absent, missing, differ, both resolved
    const sf = new Map();
    let unresolved = 0;
    for (let j = 0; j < col.count; j++) {
      const i = col.i[j], base = i * G;
      if (S.filt.resolved[i] >= 2) sfs[S.filt.carriers[i]]++;
      else unresolved++;
      const cb = lut[ds.st[base + S.g]];
      S.rows.forEach((g, k) => {
        const c = lut[ds.st[base + g]];
        per[k][c - 1]++;
        if (c !== C.MISSING && cb !== C.MISSING) {
          per[k][4]++;
          if (c !== cb) per[k][3]++;
        }
      });
      const w = ds.word("superfamily", ds.superfamily[i]);
      sf.set(w, (sf.get(w) || 0) + 1);
    }
    const top = Math.max(1, ...sfs);
    const pct = (a, b) => (b ? Math.round((100 * a) / b) + "%" : "—");
    const th = C.THEMES[S.themeName];
    el.innerHTML =
      '<p class="note">' + esc(regionText()) + "<br><b>" + fmt(col.count) + "</b> loci in view pass the filters" +
      (col.pending ? " (still loading)" : "") + "</p>" +
      "<h4>Carried by how many genomes</h4>" +
      '<div class="sfs">' + Array.from(sfs, (v, n) => '<div title="' + n + " of " + R + " genomes: " + fmt(v) +
        ' loci" style="height:' + ((100 * v) / top).toFixed(1) + '%"></div>').join("") + "</div>" +
      '<div class="sfs-axis"><span>0</span><span>' + R + " genomes</span></div>" +
      '<p class="note">loci resolved in at least two shown genomes' + (unresolved ? "; " + fmt(unresolved) +
        " others left out" : "") + "</p>" +
      "<h4>Per genome</h4>" +
      '<table class="sumtable"><thead><tr><th>Genome</th><th>present</th><th>absent</th><th>missing</th>' +
      '<th title="of the loci resolved in both, the share called otherwise than the backbone">≠ ' +
      esc(ds.labels[S.g]) + "</th><th></th></tr></thead><tbody>" +
      S.rows.map((g, k) => {
        const [p, a, m, d, b] = per[k], t = p + a + m || 1;
        return "<tr><td>" + (g === S.g ? "<b>" + esc(ds.labels[g]) + "</b>" : esc(ds.labels[g])) + "</td><td>" + fmt(p) +
          "</td><td>" + fmt(a) + "</td><td>" + fmt(m) + "</td><td>" + (g === S.g ? "" : pct(d, b)) + "</td>" +
          '<td><span class="bar3"><span style="width:' + (100 * p) / t + "%;background:" + C.STATE_COLORS.P +
          '"></span><span style="width:' + (100 * a) / t + "%;background:" + C.STATE_COLORS.E + '"></span>' +
          '<span style="width:' + (100 * m) / t + "%;background:" + th.missing + '"></span></span></td></tr>';
      }).join("") + "</tbody></table>" +
      "<h4>Superfamily</h4>" +
      '<table class="sumtable"><tbody>' + [...sf].sort((a, b) => b[1] - a[1]).map(([w, n]) =>
        "<tr><td>" + esc(w === "." ? "(none)" : w) + "</td><td>" + fmt(n) + "</td><td>" + pct(n, col.count) +
        "</td></tr>").join("") + "</tbody></table>" +
      '<div class="btns"><button id="sumcopy">copy the per-genome table</button></div>';
    $("sumcopy").addEventListener("click", () => copyText(["genome\tpresent\tabsent\tmissing\tdiffer\tresolved_both"]
      .concat(S.rows.map((g, k) => [ds.labels[g], ...per[k]].join("\t"))).join("\n") + "\n", "table copied"));
  }

  // ------------------------------------------------------------------ side panel: display

  function buildDisplay() {
    const ds = S.ds, set = S.settings, el = $("tab-display");
    el.innerHTML =
      "<h4>Rows when zoomed out</h4>" +
      '<label><input type="radio" name="rmode" value="composition"> share present, absent, missing</label>' +
      '<label><input type="radio" name="rmode" value="presence"> fraction present (of resolved)</label>' +
      '<label><input type="radio" name="rmode" value="backbone"> fraction differing from the backbone</label>' +
      '<label>Bins <select id="d-bin"><option value="0">about 40 loci each</option><option value="1">1 pixel</option>' +
      '<option value="4">4 pixels</option><option value="12">12 pixels</option></select></label>' +
      "<h4>Rows</h4>" +
      '<label>Height <input type="range" id="d-rowh" min="6" max="32" step="1"> <span id="d-rowh-v"></span>' +
      '<button id="d-rowh-auto" title="fit the rows to the window">fit</button></label>' +
      '<label><input type="checkbox" id="d-shade"> fainter colours for weaker calls</label>' +
      '<label><input type="checkbox" id="d-letters"> state letters in wide columns</label>' +
      "<h4>Theme</h4>" +
      '<select id="d-theme"><option value="auto">as the system</option><option value="light">light</option>' +
      '<option value="dark">dark</option></select>' +
      "<h4>Tracks</h4>" + ds.tracks.map((t) => '<label><input type="checkbox" class="d-track" ' +
        'value="' + t.index + '"' + (S.hiddenTracks.includes(t.index) ? "" : " checked") + "> " + esc(t.name) +
        ' <span class="muted">(' + esc(ds.labels[t.genome]) + ")</span></label>").join("") +
      '<div class="btns"><button id="d-open">open a track file…</button></div>' +
      '<input type="file" id="d-file" multiple hidden accept=".gff3,.gff,.bed,.bedgraph,.bg,.gz">' +
      '<p class="note">GFF3, BED or bedGraph (optionally .gz) in the coordinates of the genome shown, now ' +
      esc(ds.labels[S.g]) + "; or drop the files on the page. They stay until the page is closed.</p>" +
      '<h4>This run</h4><p class="note">' + esc(meta.program) + "<br>" + esc(meta.run) + "<br>" + fmt(ds.n) +
      " loci · " + ds.G + " genomes</p>";
    el.querySelectorAll('input[name="rmode"]').forEach((r) => {
      r.checked = r.value === set.rowMode;
      r.addEventListener("change", () => {
        set.rowMode = r.value;
        S.legendKey = null;
        savePrefs();
        draw();
      });
    });
    $("d-bin").value = String(set.binPx || 0);
    $("d-bin").addEventListener("change", (e) => {
      set.binPx = +e.target.value;
      savePrefs();
      draw();
    });
    const rowh = $("d-rowh");
    const showH = () => {
      rowh.value = set.rowH || rowH();
      $("d-rowh-v").textContent = set.rowH ? set.rowH + " px" : "fit";
    };
    showH();
    rowh.addEventListener("input", () => {
      set.rowH = +rowh.value;
      showH();
      savePrefs();
      draw();
    });
    $("d-rowh-auto").addEventListener("click", () => {
      set.rowH = 0;
      showH();
      savePrefs();
      draw();
    });
    for (const [id, key] of [["d-shade", "shadeTier"], ["d-letters", "letters"]]) {
      $(id).checked = !!set[key];
      $(id).addEventListener("change", (e) => {
        set[key] = e.target.checked;
        savePrefs();
        draw();
      });
    }
    $("d-theme").value = set.theme;
    $("d-theme").addEventListener("change", (e) => {
      set.theme = e.target.value;
      applyTheme();
      savePrefs();
      draw();
    });
    $("d-open").addEventListener("click", () => $("d-file").click());
    $("d-file").addEventListener("change", (e) => openTrackFiles([...e.target.files]));
    el.querySelectorAll(".d-track").forEach((x) => x.addEventListener("change", () => {
      S.hiddenTracks = [...el.querySelectorAll(".d-track")].filter((y) => !y.checked).map((y) => +y.value);
      draw();
    }));
  }

  /* Tracks from files the user opens or drops, on the genome shown (core.js addTrack). */
  async function openTrackFiles(files) {
    for (const file of files) {
      const format = C.trackFormat(file.name);
      if (!format) {
        flash(file.name + ": a track is a .gff3, .gff, .bed, .bedgraph or .bg file (optionally .gz)");
        continue;
      }
      try {
        const text = /\.gz$/i.test(file.name)
          ? await new Response(file.stream().pipeThrough(new DecompressionStream("gzip"))).text()
          : await file.text();
        const { track, dropped } = C.addTrack(S.ds, S.g, file.name, text, format);
        flash(file.name + ": " + fmt(track.rows) + (track.kind === "signal" ? " intervals" : " features") + " on " +
          S.ds.labels[S.g] + (dropped ? "; " + fmt(dropped) + " on sequences it lacks left out" : ""));
      } catch (e) {
        flash(String((e && e.message) || e));
      }
    }
    buildDisplay();
    draw();
  }

  function acceptDrops() {
    const files = (e) => e.dataTransfer && Array.from(e.dataTransfer.types || []).includes("Files");
    document.addEventListener("dragover", (e) => {
      if (!files(e)) return;
      e.preventDefault();
      document.body.classList.add("dropping");
    });
    document.addEventListener("dragleave", (e) => {
      if (e.target === document.documentElement || e.relatedTarget === null) document.body.classList.remove("dropping");
    });
    document.addEventListener("drop", (e) => {
      document.body.classList.remove("dropping");
      if (!files(e)) return;
      e.preventDefault();
      openTrackFiles([...e.dataTransfer.files]);
    });
  }

  // ------------------------------------------------------------------ details of the selected locus

  function stateChip(letter) {
    const color = C.stateColor(letter, C.THEMES[S.themeName]);
    return '<span class="st" style="background:' + color + ";color:" + C.textOn(color) + '">' + esc(letter) + "</span>";
  }

  function openDetails(i) {
    const ds = S.ds, el = $("details");
    el.hidden = false;
    const word = (k, code) => (code ? ds.word(k, code) : "—");
    const disc = ds.labels.filter((_, g) => ds.discovered(i, g));
    const p = S.filt.carriers[i], r = S.filt.resolved[i];
    const lflags = ds.word("flags", ds.lflags[i]);
    el.innerHTML =
      "<h3><span>" + esc(ds.lid(i)) + '</span><button class="close" id="dclose" title="Close (Esc)">&times;</button></h3>' +
      '<div class="sub">' + esc(ds.nameOf(i) || word("family", ds.family[i])) + "</div>" +
      "<dl>" +
      (ds.name ? "<dt>Name</dt><dd>" + esc(ds.nameOf(i) || "—") + "</dd><dt>Family</dt><dd>" +
        esc(word("family", ds.family[i])) + "</dd>" : "") +
      "<dt>Superfamily</dt><dd>" + esc(word("superfamily", ds.superfamily[i])) + "</dd>" +
      "<dt>Clade</dt><dd>" + esc(word("clade", ds.clade[i])) + "</dd>" +
      "<dt>Length</dt><dd>" + (ds.length[i] ? fmt(ds.length[i]) + " bp" : "—") + "</dd>" +
      "<dt>LTR length</dt><dd>" + (ds.ltrLen[i] ? fmt(ds.ltrLen[i]) + " bp" : "—") + "</dd>" +
      "<dt>TSD</dt><dd>" + esc(word("tsd", ds.tsd[i])) + "</dd>" +
      "<dt>Annotated in</dt><dd>" + esc(disc.join(", ") || "—") + "</dd>" +
      "<dt>Carried by</dt><dd>" + p + " of " + r + " resolved (shown genomes)</dd>" +
      (lflags !== "." ? "<dt>Flags</dt><dd>" + esc(lflags) + "</dd>" : "") +
      "</dl>" +
      '<div class="btns"><button id="dzoom">zoom to it</button><button id="dcopy">copy as TSV</button></div>' +
      "<table><thead><tr><th>Genome</th><th>State</th><th>Tier</th><th>Position</th><th>K2P</th></tr></thead><tbody>" +
      S.order.map((g) => {
        const st = ds.state(i, g), letter = ds.letter(st);
        return '<tr class="' + (S.hidden.has(g) ? "hid " : "") + (g === S.g ? "bb" : "") + '" data-g="' + g + '"><td>' +
          esc(ds.labels[g]) + "</td><td>" + stateChip(letter) + " " + esc(meta.states[letter] || "") + "</td><td>" +
          esc(meta.tiers[ds.tier(i, g)]) + '</td><td class="pos">' + (ds.where[i * ds.G + g] ? "…" : "—") +
          '</td><td class="k"></td></tr>';
      }).join("") + "</tbody></table>" +
      '<p class="note muted">Click a position to follow that genome there.</p>';
    $("dclose").addEventListener("click", () => select(-1));
    $("dzoom").addEventListener("click", () => goToLocus(i, S.g, "zoom"));
    $("dcopy").addEventListener("click", () => copyLocus(i));
    for (const tr of el.querySelectorAll("tbody tr")) {
      const g = +tr.dataset.g;
      ds.coords(i, g).then((c) => {
        if (S.sel !== i || !c) return;
        const cell = tr.querySelector(".pos");
        cell.innerHTML = '<a title="follow ' + esc(ds.labels[g]) + ' here">' + esc(c.seqid) + ":" + fmt(c.start) + "-" +
          fmt(c.end) + "</a> " + esc(c.strand === "." ? "" : c.strand) +
          (c.flags !== "." ? '<div class="flags">' + esc(c.flags) + "</div>" : "") +
          (c.eid ? '<div class="flags" title="annotated element">' + esc(c.eid) + "</div>" : "");
        cell.querySelector("a").addEventListener("click", () => goToLocus(i, g, "keep"));
        tr.querySelector(".k").textContent = c.k === null ? "" : c.k.toPrecision(3);
      }, (e) => flash(String(e.message || e)));
    }
  }

  async function copyLocus(i) {
    const ds = S.ds;
    const lines = [["genome", "state", "tier", "seqid", "start", "end", "strand", "k", "flags", "eid"].join("\t")];
    for (const g of S.order) {
      const c = await ds.coords(i, g);
      lines.push([ds.labels[g], ds.letter(ds.state(i, g)), meta.tiers[ds.tier(i, g)], c ? c.seqid : ".",
        c ? c.start : ".", c ? c.end : ".", c ? c.strand : ".", c && c.k !== null ? c.k : ".", c ? c.flags : ".",
        c && c.eid ? c.eid : "."].join("\t"));
    }
    copyText("# " + ds.lid(i) + "\t" + ds.word("family", ds.family[i]) + (ds.nameOf(i) ? "\t" + ds.nameOf(i) : "") +
      "\n" + lines.join("\n") + "\n",
      ds.lid(i) + " copied");
  }

  function copyText(text, done) {
    if (navigator.clipboard && navigator.clipboard.writeText)
      navigator.clipboard.writeText(text).then(() => flash(done), () => download(text, "text/plain", "synltr.txt"));
    else download(text, "text/plain", "synltr.txt");
  }

  // ------------------------------------------------------------------ pointer, tooltip, keys

  let drag = null;

  function canvasXY(canvas, e) {
    const r = canvas.getBoundingClientRect();
    return [e.clientX - r.left, e.clientY - r.top];
  }

  function attachPointer(canvas, part) {
    canvas.addEventListener("pointerdown", (e) => {
      if (e.button !== 0) return;
      const [x, y] = canvasXY(canvas, e);
      drag = { x0: e.clientX, from: S.view.from, to: S.view.to, moved: false, part, x, y,
        band: part === "head" && y < C.RULER_H && x > S.gutter };
      canvas.setPointerCapture(e.pointerId);
      hideTip();
    });
    canvas.addEventListener("pointermove", (e) => {
      const [x, y] = canvasXY(canvas, e);
      if (!drag) return showTip(e, part, x, y);
      const dx = e.clientX - drag.x0;
      if (Math.abs(dx) > 3) drag.moved = true;
      if (!drag.moved) return;
      if (drag.band) return showBand(canvas, drag.x, x);
      canvas.classList.add("dragging");
      const bpp = (drag.to - drag.from) / plotW();
      setView(drag.from - dx * bpp, drag.to - dx * bpp);
    });
    canvas.addEventListener("pointerup", (e) => {
      if (!drag) return;
      const [x, y] = canvasXY(canvas, e);
      canvas.classList.remove("dragging");
      const d = drag;
      drag = null;
      $("band").hidden = true;
      if (d.band && d.moved) {
        const W = plotW(), a = Math.min(d.x, x) - S.gutter, b = Math.max(d.x, x) - S.gutter;
        const v = S.view, bpp = (v.to - v.from) / W;
        setView(v.from + Math.max(0, a) * bpp, v.from + Math.min(W, b) * bpp);
        pushHash();
      } else if (!d.moved) click(part, x, y, e);
      else scheduleHash();
    });
    canvas.addEventListener("pointerleave", hideTip);
    canvas.addEventListener("dblclick", (e) => {
      const [x] = canvasXY(canvas, e);
      if (x < S.gutter) return;
      zoomAt(e.shiftKey ? 2 : 0.5, x - S.gutter);
      pushHash();
    });
    canvas.addEventListener("wheel", (e) => {
      if (e.ctrlKey || e.metaKey) {
        e.preventDefault();
        const [x] = canvasXY(canvas, e);
        const dy = e.deltaMode === 1 ? e.deltaY * 16 : e.deltaY;
        zoomAt(Math.exp(Math.max(-1, Math.min(1, dy * 0.004))), Math.max(0, x - S.gutter));
      } else if (Math.abs(e.deltaX) > Math.abs(e.deltaY) || e.shiftKey) {
        e.preventDefault();
        const d = e.shiftKey && !e.deltaX ? e.deltaY : e.deltaX;
        pan((e.deltaMode === 1 ? d * 16 : d) / plotW());
      }
    }, { passive: false });
  }

  function showBand(canvas, x0, x1) {
    const band = $("band"), vp = $("viewport").getBoundingClientRect(), r = canvas.getBoundingClientRect();
    const a = Math.max(S.gutter, Math.min(x0, x1)), b = Math.min(S.width, Math.max(x0, x1));
    band.style.left = r.left - vp.left + a + "px";
    band.style.width = Math.max(1, b - a) + "px";
    band.style.top = r.top - vp.top + "px";
    band.style.height = $("headwrap").offsetHeight + $("bodywrap").offsetHeight + "px";
    band.hidden = false;
  }

  /* Which shown row (k >= 0), the loci track (-1) or another part of the head (-2) is at canvas y. */
  function rowAt(part, y) {
    if (part === "body") {
      const k = Math.floor(y / S.rowH);
      return k >= 0 && k < S.rows.length ? k : -3;
    }
    return y >= C.RULER_H && y < C.RULER_H + C.LOCI_H ? -1 : -2;
  }

  function click(part, x, y) {
    const k = rowAt(part, y);
    if (x < S.gutter) {
      if (k >= 0) switchBackbone(S.rows[k]);
      return;
    }
    if (!S.col || !S.col.micro || k < -1) return;
    const hit = C.hitTest(scene(), S.col, x - S.gutter, k);
    if (hit && hit.locus !== undefined) {
      select(hit.locus);
      pushHash();
    }
  }

  function hideTip() {
    $("tip").hidden = true;
  }

  function placeTip(e, html) {
    const tip = $("tip");
    tip.innerHTML = html;
    tip.hidden = false;
    const w = tip.offsetWidth, h = tip.offsetHeight;
    let left = e.clientX + 14, top = e.clientY + 14;
    if (left + w > window.innerWidth - 4) left = e.clientX - w - 14;
    if (top + h > window.innerHeight - 4) top = e.clientY - h - 14;
    tip.style.left = Math.max(4, left) + "px";
    tip.style.top = Math.max(4, top) + "px";
  }

  function showTip(e, part, x, y) {
    const ds = S.ds, col = S.col;
    if (!ds || !col) return hideTip();
    const k = rowAt(part, y);
    if (x < S.gutter) {
      if (k >= 0) {
        const g = S.rows[k], grp = ds.genomes[g].group;
        return placeTip(e, "<b>" + esc(ds.labels[g]) + "</b>" + (grp ? " · " + esc(grp) : "") +
          (g === S.g ? "\nthe backbone" : "\nclick: follow this genome's coordinates"));
      }
      return hideTip();
    }
    const xp = x - S.gutter;
    const genome = ds.genomes[S.g];
    if (!genome.seqids.length) return hideTip();
    const pos = positionAt(xp);
    const where = esc(genome.seqids[pos.seq] + ":" + fmt(pos.bp));
    if (k < -1) return k === -2 && y < C.RULER_H ? placeTip(e, where + "\ndrag along the ruler to zoom there") : hideTip();
    const hit = C.hitTest(scene(), col, xp, k);
    if (!hit) return placeTip(e, where);
    if (hit.locus !== undefined) {
      const i = hit.locus;
      const lines = ["<b>" + esc(ds.lid(i)) + "</b> · " + (ds.nameOf(i) ? esc(ds.nameOf(i)) + " · " : "") +
        esc(ds.word("family", ds.family[i])) +
        (ds.superfamily[i] ? " (" + esc(ds.word("superfamily", ds.superfamily[i])) + ")" : "")];
      if (k >= 0) {
        const g = S.rows[k], letter = ds.letter(ds.state(i, g));
        const c = ds.coordsNow(i, g, () => showTip(e, part, x, y));
        lines.push("<b>" + esc(ds.labels[g]) + "</b>: " + esc(letter) + " " + esc(meta.states[letter] || "") + " · " +
          esc(meta.tiers[ds.tier(i, g)]));
        if (c === undefined) lines.push("…");
        else if (c) lines.push(esc(c.seqid) + ":" + fmt(c.start) + "-" + fmt(c.end) + " " + (c.strand === "." ? "" : c.strand) +
          (c.flags !== "." ? "  " + esc(c.flags) : ""));
      } else {
        lines.push(fmt(ds.length[i]) + " bp" + (ds.ltrLen[i] ? ", LTRs " + fmt(ds.ltrLen[i]) + " bp" : ""));
      }
      lines.push("carried by " + S.filt.carriers[i] + " of " + S.filt.resolved[i] + " resolved");
      return placeTip(e, lines.join("\n"));
    }
    const bpp = (S.view.to - S.view.from) / plotW();
    const a = positionAt(hit.bin * hit.binPx), b = positionAt((hit.bin + 1) * hit.binPx - 1e-9);
    const range = esc(rangeText(a, b)) + " (" + C.fmtSpan(bpp * hit.binPx) + ")";
    if (hit.carried) {
      const c = hit.carried, t = c.reduce((x, y2) => x + y2, 0);
      return placeTip(e, range + "\n<b>" + fmt(t) + "</b> loci: carried by all " + fmt(c[1]) + " · some " + fmt(c[2]) +
        " · one " + fmt(c[3]) + " · none " + fmt(c[4]) + (c[0] ? " · unresolved " + fmt(c[0]) : ""));
    }
    const n = hit.counts, g = S.rows[k];
    const t = n[0] + n[1] + n[2];
    if (!t) return placeTip(e, range + "\nno loci");
    return placeTip(e, range + "\n<b>" + esc(ds.labels[g]) + "</b>: " + fmt(n[0]) + " present · " + fmt(n[1]) +
      " absent · " + fmt(n[2]) + " missing" + (g !== S.g && n[4] ? "\n" + fmt(n[3]) + " of " + fmt(n[4]) +
      " resolved in both differ from " + esc(ds.labels[S.g]) : ""));
  }

  function onKey(e) {
    const tag = (e.target && e.target.tagName) || "";
    if (e.key === "Escape") {
      if (!$("help").hidden) $("help").hidden = true;
      else if (!$("hits").hidden) $("hits").hidden = true;
      else if (S.sel >= 0) select(-1);
      return;
    }
    if (/^(INPUT|SELECT|TEXTAREA)$/.test(tag) || e.ctrlKey || e.metaKey || e.altKey) return;
    const k = e.key;
    if (k === "ArrowLeft" || k === "ArrowRight") pan((k === "ArrowLeft" ? -1 : 1) * (e.shiftKey ? 0.6 : 0.15));
    else if (k === "+" || k === "=") zoomAt(0.5);
    else if (k === "-" || k === "_") zoomAt(2);
    else if (k === "Home" || k === "0") setSeq(S.view.seq);
    else if (k === "]") step(1);
    else if (k === "[") step(-1);
    else if (k === "/") $("search").focus();
    else if (k === "?") $("help").hidden = false;
    else return;
    e.preventDefault();
    scheduleHash();
  }

  // ------------------------------------------------------------------ export

  function download(data, type, name) {
    const url = URL.createObjectURL(data instanceof Blob ? data : new Blob([data], { type }));
    const a = document.createElement("a");
    a.href = url;
    a.download = name;
    document.body.appendChild(a);
    a.click();
    a.remove();
    setTimeout(() => URL.revokeObjectURL(url), 2000);
  }

  function fileStem() {
    const genome = S.ds.genomes[S.g], v = S.view;
    const where = v.seq < 0 ? "all" : genome.seqids[v.seq] + "_" + (Math.floor(v.from) + 1) + "-" + Math.ceil(v.to);
    return ("synltr_" + S.ds.labels[S.g] + "_" + where).replace(/[^\w.-]+/g, "_");
  }

  /* The whole view (head, every shown row, the legend) on a painter of `make(width, height)`. */
  function exportScene(make) {
    const sc = scene(), th = sc.theme;
    const L = C.layout(S.ds, sc);
    const col = C.collect(S.ds, S.filt, S.g, S.view, Math.max(1, Math.floor(sc.width - sc.gutter)));
    const items = C.legendItems(sc, col.count <= plotW() / 3);
    const probe = { text() {}, rect() {} };
    const legendH = C.drawLegend(probe, items, sc.gutter, 0, sc.width - sc.gutter - 8, th) + 12;
    const p = make(sc.width, L.head + L.body + legendH);
    C.render(p, sc, "all", col);
    C.drawLegend(p, items, sc.gutter, L.head + L.body + 6, sc.width - sc.gutter - 8, th);
    return p;
  }

  function exportAs(kind) {
    const th = C.THEMES[S.themeName];
    if (kind === "svg") {
      const p = exportScene((w, h) => new C.SvgPainter(w, h, th.bg));
      download(p.toString(), "image/svg+xml", fileStem() + ".svg");
    } else if (kind === "png") {
      const scale = 3.125;  // 300 dpi at 96 css pixels per inch
      let canvas = null;
      exportScene((w, h) => {
        canvas = document.createElement("canvas");
        canvas.width = Math.round(w * scale);
        canvas.height = Math.round(h * scale);
        const ctx = canvas.getContext("2d");
        ctx.scale(scale, scale);
        ctx.fillStyle = th.bg;
        ctx.fillRect(0, 0, w, h);
        return new C.CanvasPainter(ctx);
      });
      canvas.toBlob((b) => download(b, "image/png", fileStem() + ".png"), "image/png");
    } else if (kind === "tsv") exportTsv();
    else if (kind === "link") copyText(location.href.split("#")[0] + hashNow(), "link copied");
  }

  function exportTsv() {
    const ds = S.ds, col = S.col;
    if (!col) return;
    const idx = Array.from(col.i.keys()).sort((a, b) => col.x0[a] - col.x0[b]);
    const bb = ds.labels[S.g];
    const head = ["lid", ...(ds.name ? ["name"] : []), "family", "superfamily", "clade", "length", "ltr_len", "tsd",
      bb + "_seqid", bb + "_start",
      bb + "_end", "carriers", "resolved", ...S.rows.map((g) => ds.labels[g])];
    const lines = [head.join("\t")];
    for (const j of idx) {
      const i = col.i[j];
      const c = ds.coordsNow(i, S.g) || null;
      lines.push([ds.lid(i), ...(ds.name ? [ds.nameOf(i) || "."] : []), ds.word("family", ds.family[i]),
        ds.word("superfamily", ds.superfamily[i]),
        ds.word("clade", ds.clade[i]), ds.length[i] || ".", ds.ltrLen[i] || ".", ds.word("tsd", ds.tsd[i]),
        c ? c.seqid : ".", c ? c.start : ".", c ? c.end : ".", S.filt.carriers[i], S.filt.resolved[i],
        ...S.rows.map((g) => ds.letter(ds.state(i, g)))].join("\t"));
    }
    download(lines.join("\n") + "\n", "text/tab-separated-values", fileStem() + ".tsv");
    flash(fmt(idx.length) + " loci saved");
  }

  init();
})();
