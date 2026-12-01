/* synltr view, core: the data files, the run's arrays, filters, layout and drawing. No page objects here: the
   page's side is ui.js, and the tests run this file under Node.

   Coordinates: loci.tsv's are 1-based closed. On screen a base b covers [b - 1, b) of a continuous axis, so a
   locus [s, e] covers [s - 1, e). The "All" view lays a genome's sequences end to end in index order. */
(function (root, factory) {
  if (typeof module === "object" && module.exports) module.exports = factory();
  else root.SynCore = factory();
})(typeof self !== "undefined" ? self : this, function () {
  "use strict";

  const FORMAT = 1;
  const DT = { u8: Uint8Array, u16: Uint16Array, u32: Uint32Array, i32: Int32Array, f32: Float32Array,
    f64: Float64Array };

  // ------------------------------------------------------------------ data files

  function b64bytes(s) {
    if (typeof Uint8Array.fromBase64 === "function") return Uint8Array.fromBase64(s);
    if (typeof Buffer !== "undefined") return new Uint8Array(Buffer.from(s, "base64"));
    const bin = atob(s);
    const out = new Uint8Array(bin.length);
    for (let i = 0; i < bin.length; i++) out[i] = bin.charCodeAt(i);
    return out;
  }

  async function gunzip(bytes) {
    if (typeof DecompressionStream === "undefined")
      throw new Error("this browser cannot unpack the data (no DecompressionStream): use a current Chrome, Edge, " +
        "Firefox or Safari");
    const stream = new Blob([bytes]).stream().pipeThrough(new DecompressionStream("gzip"));
    return new Uint8Array(await new Response(stream).arrayBuffer());
  }

  /* The delta codec (pack.py): zigzag LEB128 varints of successive differences. Arithmetic, not bit operations:
     positions pass 2^31. */
  function unvarint(bytes, count, Type) {
    const out = new Type(count);
    let p = 0, acc = 0;
    for (let i = 0; i < count; i++) {
      let z = 0, mul = 1, b;
      do {
        b = bytes[p++];
        z += (b & 127) * mul;
        mul *= 128;
      } while (b & 128);
      acc += z % 2 === 0 ? z / 2 : -(z + 1) / 2;
      out[i] = acc;
    }
    if (p !== bytes.length) throw new Error("a delta column holds more bytes than its values");
    return out;
  }

  /* The columns and info of a container (pack.py), from its bytes after gunzip. */
  function parseContainer(raw) {
    if (raw[0] !== 83 || raw[1] !== 76 || raw[2] !== 86 || raw[3] !== 49) throw new Error("not a synltr view data file");
    const dv = new DataView(raw.buffer, raw.byteOffset, raw.byteLength);
    const hlen = dv.getUint32(4, true);
    const header = JSON.parse(new TextDecoder().decode(raw.subarray(8, 8 + hlen)));
    const cols = {};
    for (const c of header.columns) {
      const Type = DT[c.dtype];
      const count = c.shape.reduce((a, b) => a * b, 1);
      if (c.codec === "raw") {
        const at = raw.byteOffset + c.offset;
        cols[c.name] = at % Type.BYTES_PER_ELEMENT === 0 ? new Type(raw.buffer, at, count)
          : new Type(raw.slice(c.offset, c.offset + c.nbytes).buffer);
      } else if (c.codec === "delta") {
        cols[c.name] = unvarint(raw.subarray(c.offset, c.offset + c.nbytes), count, Type);
      } else throw new Error("unknown codec " + c.codec);
    }
    return { cols, info: header.info };
  }

  /* Data files by name. `fetch(name)` asks for one (the page adds a script element; synltrChunk then calls put);
     a file already given (a single-file page) is never fetched. */
  class Store {
    constructor(fetch) {
      this.fetch = fetch;
      this.given = new Map();
      this.decoded = new Map();
    }
    put(name, b64) {
      this.given.set(name, b64);
    }
    get(name) {
      if (!this.decoded.has(name)) this.decoded.set(name, this._load(name));
      return this.decoded.get(name);
    }
    async _load(name) {
      if (!this.given.has(name)) await this.fetch(name);
      const b64 = this.given.get(name);
      if (b64 === undefined) throw new Error("data file " + name + " did not load");
      this.given.delete(name);
      return parseContainer(await gunzip(b64bytes(b64)));
    }
  }

  // ------------------------------------------------------------------ the run

  function lowerBound(a, v, lo, hi) {
    while (lo < hi) {
      const m = (lo + hi) >>> 1;
      if (a[m] < v) lo = m + 1;
      else hi = m;
    }
    return lo;
  }

  function upperBound(a, v, lo, hi) {
    while (lo < hi) {
      const m = (lo + hi) >>> 1;
      if (a[m] <= v) lo = m + 1;
      else hi = m;
    }
    return lo;
  }

  /* One data file of a genome (or a track): rows sorted by sequence, then start. */
  class Chunk {
    constructor(data) {
      const c = data.cols, info = data.info;
      Object.assign(this, c);
      this.seq0 = info.seq0;
      this.seq1 = info.seq1;
      this.offsets = info.offsets;
      this.maxlen = info.maxlen;
      this.eids = info.eids || [];
      this.names = info.names || [];
      this.types = info.types || [];
      this.rows = this.start.length;
      this._rowOf = null;
    }
    /* Rows [lo, hi) on sequence s that may overlap [from, to] (1-based closed): every overlapping row is in it;
       a row in it overlaps when its end (start + len - 1) >= from. */
    rowsIn(s, from, to) {
      const a = this.offsets[s - this.seq0], b = this.offsets[s - this.seq0 + 1];
      const lo = lowerBound(this.start, from - this.maxlen[s - this.seq0] + 1, a, b);
      return [lo, upperBound(this.start, to, lo, b)];
    }
    seqOf(r) {
      return this.seq0 + upperBound(this.offsets, r, 0, this.offsets.length) - 1;
    }
    rowOf(locus) {
      if (!this._rowOf) {
        this._rowOf = new Map();
        for (let r = 0; r < this.rows; r++) this._rowOf.set(this.locus[r], r);
      }
      const r = this._rowOf.get(locus);
      return r === undefined ? -1 : r;
    }
  }

  class Dataset {
    constructor(meta, loci, store) {
      if (meta.format !== FORMAT) throw new Error("this page reads data format " + FORMAT + ", not " + meta.format);
      this.meta = meta;
      this.store = store;
      this.n = meta.n;
      this.G = meta.genomes.length;
      this.labels = meta.genomes.map((g) => g.label);
      this.alleles = meta.alleles;
      const c = loci.cols;
      this.st = c.st;
      this.where = c.where;
      this.family = c.family;
      this.superfamily = c.superfamily;
      this.clade = c.clade;
      this.tsd = c.tsd;
      this.lflags = c.flags;
      this.length = c.length;
      this.ltrLen = c.ltr_len;
      this.discovery = c.discovery;
      this.name = c.name || null;  // --names: a name per locus (index in words.name, 0 none)
      this.nb = (this.G + 7) >> 3;
      this.words = loci.info.words;
      this.lids = loci.info.lids;
      this._lidIndex = null;
      this.genomes = meta.genomes.map((g, gi) => {
        const nseq = g.seqids.length;
        const chunkOfSeq = new Int32Array(nseq);
        g.chunks.forEach((ch, ci) => chunkOfSeq.fill(ci, ch.seq0, ch.seq1));
        const offset = new Float64Array(nseq + 1);
        for (let s = 0; s < nseq; s++) offset[s + 1] = offset[s] + g.lengths[s];
        const seqIndex = new Map(g.seqids.map((name, s) => [name, s]));
        return Object.assign({}, g, { index: gi, chunkOfSeq, offset, total: offset[nseq], seqIndex });
      });
      this.tracks = (meta.tracks || []).map((t, ti) => {
        const nseq = this.genomes[t.genome].seqids.length;
        const chunkOfSeq = new Int32Array(nseq).fill(-1);
        t.chunks.forEach((ch, ci) => chunkOfSeq.fill(ci, ch.seq0, ch.seq1));
        return Object.assign({}, t, { index: ti, chunkOfSeq });
      });
      this.cache = new Map();
      this.ready = new Map();
      this.failed = new Map();  // data file name -> its load error
      const seen = new Uint8Array(16);
      for (let j = 0; j < this.st.length; j++) seen[this.st[j] & 15] = 1;
      this.used = Array.from(this.alleles).filter((a, j) => seen[j + 1]);
      if (seen[0] && !this.used.includes("U")) this.used.push("U");
    }
    lid(i) {
      return this.lids ? this.lids[i] : "L" + String(i + 1).padStart(7, "0");
    }
    findLid(text) {
      const t = text.trim().toUpperCase();
      if (!this.lids) {
        const m = /^L(\d+)$/.exec(t);
        if (!m) return -1;
        const i = parseInt(m[1], 10) - 1;
        return i >= 0 && i < this.n && this.lid(i) === t ? i : -1;
      }
      if (!this._lidIndex) this._lidIndex = new Map(this.lids.map((l, i) => [l.toUpperCase(), i]));
      const i = this._lidIndex.get(t);
      return i === undefined ? -1 : i;
    }
    state(i, g) {
      return this.st[i * this.G + g] & 15;
    }
    tier(i, g) {
      return this.st[i * this.G + g] >> 4;
    }
    letter(code) {
      return code ? this.alleles[code - 1] : ".";
    }
    word(kind, idx) {
      return this.words[kind][idx];
    }
    /* The locus's name (--names) when it has one, else null. */
    nameOf(i) {
      return this.name && this.name[i] ? this.words.name[this.name[i]] : null;
    }
    /* What to call the locus: its name, else its family, else its lid. */
    title(i) {
      const fam = this.words.family[this.family[i]];
      return this.nameOf(i) || (fam !== "." ? fam : this.lid(i));
    }
    discovered(i, g) {
      return (this.discovery[i * this.nb + (g >> 3)] >> (g & 7)) & 1;
    }
    /* The data file `ci` of genome g (or track `ti` with kind "t"), as a promise of its Chunk. */
    chunk(kind, gi, ci) {
      const name = kind === "t" ? this.tracks[gi].chunks[ci].name : this.genomes[gi].chunks[ci].name;
      if (!this.cache.has(name)) {
        this.cache.set(name, this.store.get(name).then((d) => {
          const ch = new Chunk(d);
          this.ready.set(name, ch);
          return ch;
        }, (e) => {
          this.failed.set(name, e);
          throw e;
        }));
      }
      return this.cache.get(name);
    }
    /* The Chunk if loaded, else null (and its load starts; `then` runs when it is ready). */
    chunkNow(kind, gi, ci, then) {
      const name = kind === "t" ? this.tracks[gi].chunks[ci].name : this.genomes[gi].chunks[ci].name;
      const ch = this.ready.get(name);
      if (ch || this.failed.has(name)) return ch || null;
      const p = this.chunk(kind, gi, ci);
      if (then) p.then(then, then);
      return null;
    }
    /* The load errors so far, one line each. */
    failures() {
      return Array.from(this.failed, ([name, e]) => name + ": " + ((e && e.message) || e));
    }
    /* Locus i's coordinates in genome g: {seq, start, end, strand, k, flags, eid}, null without any; a promise. */
    async coords(i, g) {
      const w = this.where[i * this.G + g];
      if (!w) return null;
      return this._coords(await this.chunk("g", g, w - 1), i, g);
    }
    /* The same now: undefined while its data file loads (`then` runs when it is ready). */
    coordsNow(i, g, then) {
      const w = this.where[i * this.G + g];
      if (!w) return null;
      const ch = this.chunkNow("g", g, w - 1, then);
      return ch ? this._coords(ch, i, g) : undefined;
    }
    _coords(ch, i, g) {
      const r = ch.rowOf(i);
      if (r < 0) return null;
      const start = ch.start[r], end = start + ch.len[r] - 1;
      const e = ch.eid[r];
      const seq = ch.seqOf(r);
      const seqid = this.genomes[g].seqids[seq];
      const eid = e === 0 ? null : e === 1 ? this.labels[g] + "|" + seqid + ":" + start + "-" + end : ch.eids[e - 2];
      const k = ch.k[r];
      return { seq, seqid, start, end, strand: this.meta.strands[ch.strand[r]], k: Number.isNaN(k) ? null : k,
        flags: this.words.flags[ch.flags[r]], eid };
    }
  }

  // ------------------------------------------------------------------ filters

  const PRESENT = 1, ABSENT = 2, MISSING = 3;
  // carried-by classes of a locus among the shown genomes (the loci track)
  const CARRIED = ["unresolved", "all", "some", "one", "none"];

  const DEFAULT_SETTINGS = { minTier: 0, inferredAbsent: false };
  const DEFAULT_FILTERS = { superfamily: null, clade: null, family: "", lenMin: null, lenMax: null,
    carriersMin: null, carriersMax: null, polymorphic: false, backbone: "any", excludeFlags: [] };

  /* st byte -> class: PRESENT (P S T), ABSENT (E; A too with inferredAbsent), MISSING (the rest, no state, or a
     call below minTier; a member's own annotation, tier annot, passes any minTier). */
  function classTable(alleles, settings) {
    const lut = new Uint8Array(256);
    for (let b = 0; b < 256; b++) {
      const s = b & 15, tier = b >> 4;
      const letter = s ? alleles[s - 1] : ".";
      let c = MISSING;
      if ("PST".includes(letter)) c = PRESENT;
      else if (letter === "E" || (letter === "A" && settings.inferredAbsent)) c = ABSENT;
      if (c !== MISSING && tier < settings.minTier) c = MISSING;
      lut[b] = c;
    }
    return lut;
  }

  function familyMatcher(text) {
    const t = (text || "").trim();
    if (!t) return null;
    const m = /^\/(.*)\/([a-z]*)$/.exec(t);
    if (m) {
      try {
        const flags = m[2].replace(/[gy]/g, "");  // test() with g or y would carry lastIndex across words
        const re = new RegExp(m[1], flags.includes("i") ? flags : flags + "i");
        return (s) => re.test(s);
      } catch (e) {
        return () => false;
      }
    }
    const low = t.toLowerCase();
    return (s) => s.toLowerCase().includes(low);
  }

  /* Per-locus counts and the filter mask for the shown genomes `shown` (genome indexes) and backbone g.
     Returns {lut, carriers, resolved, cls (carried-by class index), mask, pass, shown, cl}: cl[i * R + k] is locus
     i's class in shown genome k (R shown genomes), which the bins read. */
  function applyFilters(ds, settings, filters, shown, g) {
    const n = ds.n, G = ds.G, st = ds.st;
    const lut = classTable(ds.alleles, settings);
    const carriers = new Uint16Array(n), resolved = new Uint16Array(n), cls = new Uint8Array(n);
    const R = shown.length, cl = new Uint8Array(n * R);
    const mask = new Uint8Array(n);
    // the family text matches a locus's family or, with --names, its name
    const famTest = filters.family ? familyMatcher(filters.family) : null;
    const famOk = wordMask(ds.words.family, famTest);
    const nameOk = famTest && ds.name ? wordMask(ds.words.name, famTest) : null;
    const sfOk = setMask(ds.words.superfamily.length, filters.superfamily);
    const clOk = setMask(ds.words.clade.length, filters.clade);
    const flOk = new Uint8Array(ds.words.flags.length).fill(1);
    if (filters.excludeFlags && filters.excludeFlags.length) {
      ds.words.flags.forEach((w, j) => {
        const words = w.split(",");
        if (filters.excludeFlags.some((f) => words.includes(f))) flOk[j] = 0;
      });
    }
    const lenMin = filters.lenMin ?? -Infinity, lenMax = filters.lenMax ?? Infinity;
    const cMin = filters.carriersMin ?? -Infinity, cMax = filters.carriersMax ?? Infinity;
    const bb = filters.backbone;
    let pass = 0;
    for (let i = 0; i < n; i++) {
      let p = 0, a = 0;
      const base = i * G, out = i * R;
      for (let k = 0; k < R; k++) {
        const c = lut[st[base + shown[k]]];
        cl[out + k] = c;
        if (c === PRESENT) p++;
        else if (c === ABSENT) a++;
      }
      carriers[i] = p;
      resolved[i] = p + a;
      cls[i] = p + a < 2 ? 0 : p === 0 ? 4 : a === 0 ? 1 : p === 1 ? 3 : 2;
      let ok = (famOk[ds.family[i]] || (nameOk !== null && ds.name[i] > 0 && nameOk[ds.name[i]])) &&
        sfOk[ds.superfamily[i]] && clOk[ds.clade[i]] && flOk[ds.lflags[i]];
      if (ok) {
        const L = ds.length[i];
        ok = L >= lenMin && L <= lenMax && p >= cMin && p <= cMax && (!filters.polymorphic || (p > 0 && a > 0));
      }
      if (ok && bb !== "any") {
        const c = lut[st[base + g]];
        ok = bb === "present" ? c === PRESENT : bb === "absent" ? c === ABSENT : c === MISSING;
      }
      mask[i] = ok ? 1 : 0;
      pass += mask[i];
    }
    return { lut, carriers, resolved, cls, mask, pass, shown: shown.slice(), cl };
  }

  function wordMask(words, test) {
    const m = new Uint8Array(words.length).fill(1);
    if (test) words.forEach((w, j) => (m[j] = test(w) ? 1 : 0));
    return m;
  }

  function setMask(size, keep) {
    const m = new Uint8Array(size).fill(keep ? 0 : 1);
    if (keep) for (const j of keep) if (j < size) m[j] = 1;
    return m;
  }

  // ------------------------------------------------------------------ the view

  /* The pieces of the backbone's sequences in view [from, to) (layout axis): {s, a, b, x0}, a..b the piece in
     sequence coordinates (continuous, 0-based), x0 the sequence's start on the layout axis. */
  function segments(genome, seq, from, to) {
    if (!genome.seqids.length) return [];
    if (seq >= 0) return [{ s: seq, a: Math.max(0, from), b: Math.min(genome.lengths[seq], to), x0: 0 }];
    const out = [];
    const off = genome.offset;
    let s = Math.max(0, upperBound(off, from, 0, off.length) - 1);
    for (; s < genome.seqids.length && off[s] < to; s++) {
      const a = Math.max(0, from - off[s]), b = Math.min(genome.lengths[s], to - off[s]);
      if (b > a) out.push({ s, a, b, x0: off[s] });
    }
    return out;
  }

  /* The loci in view that pass the filters: {count, i, x0, x1, pending} with x in plot pixels; pending: data
     files still loading (`then` runs as each arrives). */
  function collect(ds, filt, g, view, width, then) {
    const genome = ds.genomes[g];
    const segs = segments(genome, view.seq, view.from, view.to);
    const bpp = (view.to - view.from) / width;
    let cap = 0;
    const parts = [];
    let pending = 0;
    let failed = 0;
    for (const seg of segs) {
      const ci = genome.chunkOfSeq[seg.s];
      const ch = ds.chunkNow("g", g, ci, then);
      if (!ch) {
        if (ds.failed.has(genome.chunks[ci].name)) failed++;
        else pending++;
        continue;
      }
      const [lo, hi] = ch.rowsIn(seg.s, Math.floor(seg.a) + 1, Math.ceil(seg.b));
      parts.push([ch, seg, lo, hi]);
      cap += hi - lo;
    }
    const I = new Int32Array(cap), X0 = new Float64Array(cap), X1 = new Float64Array(cap);
    let n = 0;
    const mask = filt.mask;
    for (const [ch, seg, lo, hi] of parts) {
      const from1 = Math.floor(seg.a) + 1;
      const shift = seg.x0 - view.from;
      for (let r = lo; r < hi; r++) {
        const i = ch.locus[r];
        if (!mask[i]) continue;
        const s = ch.start[r], e = s + ch.len[r] - 1;
        if (e < from1) continue;
        I[n] = i;
        X0[n] = (shift + s - 1) / bpp;
        X1[n] = (shift + e) / bpp;
        n++;
      }
    }
    return { count: n, i: I.subarray(0, n), x0: X0.subarray(0, n), x1: X1.subarray(0, n), pending, failed, bpp,
      segs };
  }

  /* Bins of binPx pixels (default 1) over the plot's W pixels, of the collected loci: per bin x and shown row k,
     counts [present, absent, missing, differ, both] at ((x * R) + k) * 5 (a locus's rows side by side), NB bins;
     differ/both: calls resolved in the row and the backbone, and how many differ. Per bin x, the loci by
     carried-by class at x * 5 + class. A locus counts in every bin it covers. */
  function bins(ds, filt, g, rows, col, W, binPx) {
    const bp = binPx || 1, NB = Math.ceil(W / bp);
    const R = rows.length, G = ds.G, st = ds.st, lut = filt.lut;
    const counts = new Uint32Array(NB * R * 5), summary = new Uint32Array(NB * 5);
    // the classes applyFilters kept, when it ran for these rows
    const same = filt.cl && filt.shown && filt.shown.length === R && filt.shown.every((x, k) => x === rows[k]);
    const cl = same ? filt.cl : null;
    for (let j = 0; j < col.count; j++) {
      const i = col.i[j];
      const q0 = Math.floor(col.x0[j]), q1 = Math.floor(Math.max(col.x0[j], col.x1[j] - 1e-6));
      if (q1 < 0 || q0 >= W) continue;
      const p0 = Math.floor(Math.max(0, q0) / bp), p1 = Math.floor(Math.min(W - 1, q1) / bp);
      const base = i * G, ib = i * R;
      const cb = lut[st[base + g]];
      const kind = filt.cls[i];
      for (let x = p0; x <= p1; x++) {
        summary[x * 5 + kind]++;
        let o = x * R * 5;
        for (let k = 0; k < R; k++, o += 5) {
          const c = cl ? cl[ib + k] : lut[st[base + rows[k]]];
          counts[o + c - 1]++;
          if (c !== MISSING && cb !== MISSING) {
            counts[o + 4]++;
            if (c !== cb) counts[o + 3]++;
          }
        }
      }
    }
    return { counts, summary, W: NB, R, binPx: bp };
  }

  /* Bin width zoomed out: the setting, or (0) wide enough to hold about 40 loci, 1 to 12 pixels. */
  function binWidth(settings, count, W) {
    if (settings && settings.binPx) return settings.binPx;
    return Math.max(1, Math.min(12, Math.ceil((40 * W) / Math.max(1, count))));
  }

  // ------------------------------------------------------------------ numbers and names

  function niceStep(span, target) {
    const raw = span / Math.max(1, target);
    const p = Math.pow(10, Math.floor(Math.log10(raw)));
    for (const m of [1, 2, 5, 10]) if (m * p >= raw) return Math.max(1, m * p);
    return Math.max(1, 10 * p);
  }

  function group3(n) {
    return String(Math.round(n)).replace(/\B(?=(\d{3})+(?!\d))/g, ",");
  }

  /* A position for a ruler with ticks every `step` bp: Mb, kb or bp with just the decimals the step needs. */
  function fmtTick(v, step) {
    if (step >= 1e5) return trim((v / 1e6).toFixed(decimals(step / 1e6))) + " Mb";
    if (step >= 100) return trim((v / 1e3).toFixed(decimals(step / 1e3))) + " kb";
    return group3(v);
  }

  /* The decimals a step needs (0.25 -> 2). */
  function decimals(x) {
    const s = trim(x.toFixed(6));
    const k = s.indexOf(".");
    return k < 0 ? 0 : s.length - k - 1;
  }

  function trim(s) {
    return s.includes(".") ? s.replace(/\.?0+$/, "") : s;
  }

  function fmtSpan(bp) {
    if (bp >= 1e6) return trim((bp / 1e6).toFixed(bp >= 1e8 ? 0 : bp >= 1e7 ? 1 : 2)) + " Mb";
    if (bp >= 1e3) return trim((bp / 1e3).toFixed(bp >= 1e5 ? 0 : bp >= 1e4 ? 1 : 2)) + " kb";
    return Math.round(bp) + " bp";
  }

  function parseBp(text) {
    const m = /^([\d.,]+)\s*([kmg]?)b?$/i.exec(text.trim());
    if (!m) return NaN;
    const v = parseFloat(m[1].replace(/,/g, ""));
    return v * ({ "": 1, k: 1e3, m: 1e6, g: 1e9 })[m[2].toLowerCase()];
  }

  function findSeq(genome, name) {
    if (genome.seqIndex.has(name)) return genome.seqIndex.get(name);
    const low = name.toLowerCase();
    for (const [s, j] of genome.seqIndex) if (s.toLowerCase() === low) return j;
    // chr1 ~ 1 ~ Chr01: compare the trailing number when the names differ only in their prefix
    const num = /(\d+)$/.exec(name);
    if (num) {
      const want = parseInt(num[1], 10);
      const hits = genome.seqids.map((s, j) => [s, j]).filter(([s]) => {
        const m = /^(?:chr|chromosome|Chr|CHR)?_?0*(\d+)$/.exec(s);
        return m && parseInt(m[1], 10) === want;
      });
      if (hits.length === 1 && /^(?:chr|chromosome)?_?0*\d+$/i.test(name)) return hits[0][1];
    }
    return -1;
  }

  /* What the search box asks for, in genome g unless it names another:
       {kind: "region", g, seq, from, to}   sequence[:start[-end]] (1-based, commas, k/M suffixes), "all"
       {kind: "locus", i}                   a lid
       {kind: "text", text}                 anything else: an element name or a family, for the page to look up
     Returns {kind: "error", message} for a region it cannot place. */
  function parseQuery(q, ds, g) {
    q = q.trim();
    if (!q) return null;
    if (/^L\d+$/i.test(q)) {
      const i = ds.findLid(q);
      if (i >= 0) return { kind: "locus", i };
    }
    let gq = g, rest = q;
    const pre = /^([^:\s]+?)\s*:\s*(.+)$/.exec(q);
    if (pre && ds.labels.includes(pre[1]) && !/^[\d.,]+[kmg]?b?(\s*-|$)/i.test(pre[2])) {
      gq = ds.labels.indexOf(pre[1]);
      rest = pre[2];
    } else if (ds.labels.includes(q)) {
      return { kind: "region", g: ds.labels.indexOf(q), seq: -1, from: 0, to: ds.genomes[ds.labels.indexOf(q)].total };
    }
    const genome = ds.genomes[gq];
    if (/^all$/i.test(rest)) return { kind: "region", g: gq, seq: -1, from: 0, to: genome.total };
    const m = /^(.+?)(?::\s*([\d.,]+\s*[kmg]?b?)(?:\s*(?:-|\.\.)\s*([\d.,]+\s*[kmg]?b?))?)?$/i.exec(rest);
    if (m) {
      const s = findSeq(genome, m[1].trim());
      if (s >= 0) {
        const len = genome.lengths[s];
        if (m[2] === undefined) return { kind: "region", g: gq, seq: s, from: 0, to: len };
        const a = parseBp(m[2]);
        if (m[3] === undefined) {
          const half = 500;
          return { kind: "region", g: gq, seq: s, from: Math.max(0, a - 1 - half), to: Math.min(len, a + half),
            mark: a };
        }
        const b = parseBp(m[3]);
        if (!(a >= 1 && b >= a)) return { kind: "error", message: "a region is start-end with 1 <= start <= end" };
        return { kind: "region", g: gq, seq: s, from: a - 1, to: Math.min(len, b) };
      }
      if (gq !== g) return { kind: "error", message: ds.labels[gq] + " has no sequence " + m[1].trim() };
    }
    return { kind: "text", text: q };
  }

  // ------------------------------------------------------------------ colours

  const STATE_COLORS = { P: "#0072B2", S: "#56B4E9", T: "#009E73", E: "#E69F00", A: "#F0E442", D: "#D55E00",
    O: "#CC79A7", G: "#7F7F7F", N: "#444444", U: null, ".": null };
  const CARRIED_COLORS = { all: "#4B4B8F", some: "#2BA6A0", one: "#C51B7D", none: "#A6761D", unresolved: null };
  const THEMES = {
    light: { bg: "#ffffff", fg: "#1f2328", muted: "#6e7781", faint: "#d0d7de", grid: "rgba(31,35,40,0.07)",
      band: "rgba(31,35,40,0.035)", missing: "#d9d9d9", accent: "#cf222e", select: "rgba(207,34,46,0.12)",
      ramp0: "#f2f2f2" },
    dark: { bg: "#0d1117", fg: "#e6edf3", muted: "#8d96a0", faint: "#30363d", grid: "rgba(230,237,243,0.08)",
      band: "rgba(230,237,243,0.04)", missing: "#3d434b", accent: "#ff7b72", select: "rgba(255,123,114,0.16)",
      ramp0: "#2a2f36" },
  };
  const GROUP_COLORS = ["#0072B2", "#E69F00", "#009E73", "#CC79A7", "#56B4E9", "#D55E00", "#F0E442", "#999999"];

  function stateColor(letter, theme) {
    return STATE_COLORS[letter] || theme.missing;
  }

  function hex(c) {
    const v = parseInt(c.slice(1), 16);
    return [(v >> 16) & 255, (v >> 8) & 255, v & 255];
  }

  function mix(c0, c1, t) {
    const a = hex(c0), b = hex(c1);
    const v = a.map((x, j) => Math.round(x + (b[j] - x) * t));
    return "#" + v.map((x) => x.toString(16).padStart(2, "0")).join("");
  }

  /* Colour ramps, 64 steps: presence fraction (absent orange - neutral - present blue) and the fraction that
     differs from the backbone (neutral to deep purple). */
  function ramps(theme) {
    const pres = [], diff = [];
    for (let j = 0; j < 64; j++) {
      const t = j / 63;
      pres.push(t < 0.5 ? mix("#E69F00", theme.ramp0, t * 2) : mix(theme.ramp0, "#0072B2", (t - 0.5) * 2));
      diff.push(t < 0.5 ? mix(theme.ramp0, "#CC79A7", t * 2) : mix("#CC79A7", "#5B1A4A", (t - 0.5) * 2));
    }
    return { pres, diff };
  }

  const paleMemo = new Map();

  /* `color` at strength `op` over the theme's background, as an opaque colour. */
  function pale(color, op, th) {
    const key = color + op + th.bg;
    let c = paleMemo.get(key);
    if (!c) {
      c = mix(th.bg, color, op);
      paleMemo.set(key, c);
    }
    return c;
  }

  function textOn(color) {
    const [r, g, b] = hex(color);
    return 0.299 * r + 0.587 * g + 0.114 * b > 150 ? "#000000" : "#ffffff";
  }

  // ------------------------------------------------------------------ painters

  /* The drawing calls the renderer makes; CanvasPainter draws them on a 2D context, SvgPainter writes SVG. */
  class CanvasPainter {
    constructor(ctx) {
      this.ctx = ctx;
    }
    rect(x, y, w, h, color, opacity) {
      const c = this.ctx;
      if (opacity !== undefined && opacity < 1) c.globalAlpha = opacity;
      c.fillStyle = color;
      c.fillRect(x, y, w, h);
      if (opacity !== undefined && opacity < 1) c.globalAlpha = 1;
    }
    rects(color, xywh, opacity) {
      if (!xywh.length) return;
      const c = this.ctx;
      if (opacity !== undefined && opacity < 1) c.globalAlpha = opacity;
      c.fillStyle = color;
      c.beginPath();
      for (let j = 0; j < xywh.length; j += 4) c.rect(xywh[j], xywh[j + 1], xywh[j + 2], xywh[j + 3]);
      c.fill();
      if (opacity !== undefined && opacity < 1) c.globalAlpha = 1;
    }
    line(x1, y1, x2, y2, color, width) {
      const c = this.ctx;
      c.strokeStyle = color;
      c.lineWidth = width || 1;
      c.beginPath();
      c.moveTo(x1, y1);
      c.lineTo(x2, y2);
      c.stroke();
    }
    strokeRect(x, y, w, h, color, width) {
      const c = this.ctx;
      c.strokeStyle = color;
      c.lineWidth = width || 1;
      c.strokeRect(x, y, w, h);
    }
    poly(points, color) {
      const c = this.ctx;
      c.fillStyle = color;
      c.beginPath();
      c.moveTo(points[0], points[1]);
      for (let j = 2; j < points.length; j += 2) c.lineTo(points[j], points[j + 1]);
      c.closePath();
      c.fill();
    }
    text(s, x, y, o) {
      const c = this.ctx;
      c.font = (o.weight || "normal") + " " + (o.size || 11) + "px " + FONT;
      c.fillStyle = o.color;
      c.textAlign = o.align || "left";
      c.textBaseline = o.baseline || "middle";
      c.fillText(s, x, y);
    }
    clip(x, y, w, h) {
      const c = this.ctx;
      c.save();
      c.beginPath();
      c.rect(x, y, w, h);
      c.clip();
    }
    unclip() {
      this.ctx.restore();
    }
  }

  const FONT = "system-ui, -apple-system, 'Segoe UI', Roboto, Helvetica, Arial, sans-serif";
  const SVG_FONT = "Helvetica, Arial, sans-serif";

  function esc(s) {
    return String(s).replace(/[&<>"]/g, (ch) => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;" })[ch]);
  }

  function num(v) {
    return Math.round(v * 100) / 100;
  }

  function fillAttr(color, opacity) {
    const m = /^rgba\((\d+),\s*(\d+),\s*(\d+),\s*([\d.]+)\)$/.exec(color);
    if (m) return 'fill="rgb(' + m[1] + "," + m[2] + "," + m[3] + ')" fill-opacity="' +
      num((opacity ?? 1) * parseFloat(m[4])) + '"';
    return 'fill="' + color + '"' + (opacity !== undefined && opacity < 1 ? ' fill-opacity="' + num(opacity) + '"' : "");
  }

  function strokeAttr(color, width) {
    const m = /^rgba\((\d+),\s*(\d+),\s*(\d+),\s*([\d.]+)\)$/.exec(color);
    const w = ' stroke-width="' + num(width || 1) + '"';
    if (m) return 'stroke="rgb(' + m[1] + "," + m[2] + "," + m[3] + ')" stroke-opacity="' + m[4] + '"' + w;
    return 'stroke="' + color + '"' + w;
  }

  class SvgPainter {
    constructor(width, height, background) {
      this.width = width;
      this.height = height;
      this.parts = [];
      this.clips = 0;
      this.open = 0;
      if (background) this.parts.push('<rect width="' + width + '" height="' + height + '" fill="' + background + '"/>');
    }
    rect(x, y, w, h, color, opacity) {
      this.parts.push('<rect x="' + num(x) + '" y="' + num(y) + '" width="' + num(w) + '" height="' + num(h) + '" ' +
        fillAttr(color, opacity) + "/>");
    }
    rects(color, xywh, opacity) {
      if (!xywh.length) return;
      let d = "";
      for (let j = 0; j < xywh.length; j += 4)
        d += "M" + num(xywh[j]) + " " + num(xywh[j + 1]) + "h" + num(xywh[j + 2]) + "v" + num(xywh[j + 3]) + "h" +
          num(-xywh[j + 2]) + "z";
      this.parts.push('<path d="' + d + '" ' + fillAttr(color, opacity) + "/>");
    }
    line(x1, y1, x2, y2, color, width) {
      this.parts.push('<line x1="' + num(x1) + '" y1="' + num(y1) + '" x2="' + num(x2) + '" y2="' + num(y2) + '" ' +
        strokeAttr(color, width) + "/>");
    }
    strokeRect(x, y, w, h, color, width) {
      this.parts.push('<rect x="' + num(x) + '" y="' + num(y) + '" width="' + num(w) + '" height="' + num(h) +
        '" fill="none" ' + strokeAttr(color, width) + "/>");
    }
    poly(points, color) {
      const pts = [];
      for (let j = 0; j < points.length; j += 2) pts.push(num(points[j]) + "," + num(points[j + 1]));
      this.parts.push('<polygon points="' + pts.join(" ") + '" ' + fillAttr(color) + "/>");
    }
    text(s, x, y, o) {
      const anchor = { left: "start", center: "middle", right: "end" }[o.align || "left"];
      const base = { middle: "central", top: "hanging", bottom: "auto", alphabetic: "auto" }[o.baseline || "middle"];
      this.parts.push('<text x="' + num(x) + '" y="' + num(y) + '" font-family="' + SVG_FONT + '" font-size="' +
        (o.size || 11) + '"' + (o.weight && o.weight !== "normal" ? ' font-weight="' + o.weight + '"' : "") +
        ' text-anchor="' + anchor + '" dominant-baseline="' + base + '" ' + fillAttr(o.color) + ">" + esc(s) +
        "</text>");
    }
    clip(x, y, w, h) {
      const id = "c" + this.clips++;
      this.parts.push('<clipPath id="' + id + '"><rect x="' + num(x) + '" y="' + num(y) + '" width="' + num(w) +
        '" height="' + num(h) + '"/></clipPath><g clip-path="url(#' + id + ')">');
      this.open++;
    }
    unclip() {
      if (this.open > 0) {
        this.parts.push("</g>");
        this.open--;
      }
    }
    toString() {
      while (this.open > 0) this.unclip();
      return '<svg xmlns="http://www.w3.org/2000/svg" width="' + this.width + '" height="' + this.height +
        '" viewBox="0 0 ' + this.width + " " + this.height + '">\n' + this.parts.join("\n") + "\n</svg>\n";
    }
  }

  function textWidth(s, size) {
    return s.length * size * 0.58;
  }

  // ------------------------------------------------------------------ layout and drawing

  const RULER_H = 34, LOCI_H = 46, TRACK_H = 38, GAP = 6;

  /* Heights of the parts: the head (ruler, loci track, extra tracks of the backbone) and the body (one row per
     shown genome). */
  function layout(ds, scene) {
    const tracks = ds.tracks.filter((t) => t.genome === scene.g && !(scene.hiddenTracks || []).includes(t.index));
    const head = RULER_H + LOCI_H + tracks.length * (TRACK_H + 2) + GAP;
    const body = scene.rows.length * scene.rowH + 4;
    return { tracks, head, body };
  }

  /* Draw part "head", "body" or "all" (both, the body below the head) of the scene on `painter`; returns the
     collected loci and bins (hit tests and counts read them). scene: {ds, filt, g, rows, view: {seq, from, to},
     width, gutter, rowH, theme, settings: {rowMode, shadeTier, letters}, sel, col (reuse)}. */
  function render(painter, scene, part, col) {
    const ds = scene.ds, th = scene.theme;
    const L = layout(ds, scene);
    const W = Math.max(1, Math.floor(scene.width - scene.gutter));
    col = col || collect(ds, scene.filt, scene.g, scene.view, W, scene.onload);
    const micro = col.count <= W / 3;
    const binned = micro ? null : col.bins ||
      (col.bins = bins(ds, scene.filt, scene.g, scene.rows, col, W, binWidth(scene.settings, col.count, W)));
    const ox = scene.gutter;
    if (part === "head" || part === "all") {
      drawRuler(painter, scene, col, W, 0);
      drawLociTrack(painter, scene, col, binned, W, RULER_H, micro);
      let y = RULER_H + LOCI_H;
      for (const t of L.tracks) {
        drawTrack(painter, scene, t, W, y + 2);
        y += TRACK_H + 2;
      }
    }
    if (part === "body" || part === "all") {
      const y0 = part === "all" ? L.head : 0;
      drawRows(painter, scene, col, binned, W, y0, micro);
    }
    if (scene.sel >= 0) drawSelection(painter, scene, col, W, part, L);
    if ((col.pending || col.failed) && part !== "body") {
      painter.text(col.failed ? "some data files failed to load" : "loading…", ox + W - 4, 10,
        { color: col.failed ? th.accent : th.muted, size: 11, align: "right" });
    }
    col.micro = micro;
    col.W = W;
    col.layout = L;
    return col;
  }

  function drawRuler(p, scene, col, W, y) {
    const th = scene.theme, ox = scene.gutter, v = scene.view;
    const genome = scene.ds.genomes[scene.g];
    const span = v.to - v.from;
    p.rect(0, y, ox + W, RULER_H, th.bg);
    const label = scene.ds.labels[scene.g];
    const where = v.seq >= 0 ? genome.seqids[v.seq] : "all sequences";
    p.text(label, ox - 8, y + 10, { color: th.fg, size: 11, weight: "bold", align: "right" });
    p.text(where, ox - 8, y + 24, { color: th.muted, size: 11, align: "right" });
    p.line(ox, y + RULER_H - 6.5, ox + W, y + RULER_H - 6.5, th.muted, 1);
    if (v.seq >= 0) {
      const step = niceStep(span, W / 90);
      const first = Math.ceil(v.from / step) * step;
      for (let t = first; t <= v.to; t += step) {
        const x = ox + ((t - v.from) / span) * W;
        p.line(x, y + RULER_H - 12, x, y + RULER_H - 6.5, th.muted, 1);
        if (x > ox + 12 && x < ox + W - 12)
          p.text(fmtTick(t === 0 ? 1 : t, step), x, y + RULER_H - 19, { color: th.fg, size: 10, align: "center" });
      }
    } else {
      let last = -Infinity;
      for (const seg of col.segs) {
        const x = ox + ((seg.x0 - v.from) / span) * W;
        const w = (genome.lengths[seg.s] / span) * W;
        if (x - last < 3) continue;  // many small scaffolds: one tick per few pixels
        last = x;
        p.line(x, y + 8, x, y + RULER_H - 6.5, th.muted, 1);
        const name = genome.seqids[seg.s];
        if (w > textWidth(name, 10) + 6)
          p.text(name, x + Math.min(w, ox + W - x) / 2, y + RULER_H - 19, { color: th.fg, size: 10, align: "center" });
      }
    }
    p.text(fmtSpan(span), ox + W, y + 7, { color: th.muted, size: 10, align: "right" });
  }

  function carriedColor(k, th) {
    return CARRIED_COLORS[CARRIED[k]] || th.missing;
  }

  function drawLociTrack(p, scene, col, binned, W, y, micro) {
    const th = scene.theme, ox = scene.gutter, ds = scene.ds;
    p.text("loci", ox - 8, y + LOCI_H / 2, { color: th.fg, size: 11, align: "right" });
    p.rect(ox, y + 2, W, LOCI_H - 4, th.band);
    p.clip(ox, y, W, LOCI_H);
    if (micro) {
      // lanes: nested and overlapping loci side by side, longest first in each lane
      const order = Array.from(col.i.keys()).sort((a, b) => col.x0[a] - col.x0[b] || col.x1[b] - col.x1[a]);
      const lanes = [], laneOf = new Int8Array(col.count);
      for (const j of order) {
        let l = lanes.findIndex((end) => end <= col.x0[j] - 1);
        if (l < 0) {
          if (lanes.length < 4) l = lanes.push(0) - 1;
          else l = 3;
        }
        lanes[l] = Math.max(lanes[l], col.x1[j]);
        laneOf[j] = l;
      }
      const nl = Math.max(1, lanes.length), lh = Math.min(16, (LOCI_H - 8) / nl);
      const g = scene.g;
      for (const j of order) {
        const i = col.i[j];
        const x0 = ox + col.x0[j], w = Math.max(2, col.x1[j] - col.x0[j]);
        const ly = y + 4 + laneOf[j] * lh;
        const color = carriedColor(scene.filt.cls[i], th);
        const letter = ds.letter(ds.state(i, g));
        if ("PST".includes(letter) && w > 3) {
          p.rect(x0, ly + lh * 0.25, w, lh * 0.5, color);
          const ltr = (ds.ltrLen[i] / col.bpp);
          if (ltr >= 1.5 && letter !== "S") {
            p.rect(x0, ly + 1, Math.min(ltr, w / 2), lh - 2, color);
            p.rect(x0 + w - Math.min(ltr, w / 2), ly + 1, Math.min(ltr, w / 2), lh - 2, color);
          } else if (letter === "S") p.rect(x0, ly + 1, w, lh - 2, color);
        } else if (w <= 6) {
          // an insertion the backbone lacks: a marker on its site
          const cx = x0 + w / 2;
          p.poly([cx - 4, ly + 1, cx + 4, ly + 1, cx, ly + lh - 1], color);
        } else p.rect(x0, ly + lh * 0.3, w, lh * 0.4, color);
        if (w > 60 && lh >= 10) {
          const label = ds.title(i);
          if (textWidth(label, 9) < w - 8)
            p.text(label, x0 + w / 2, ly + lh / 2, { color: textOn(color), size: 9, align: "center" });
        }
      }
    } else {
      // histogram: loci per pixel, stacked by how many shown genomes carry them
      const s = binned.summary, NB = binned.W, bp = binned.binPx;
      let top = 1;
      for (let x = 0; x < NB; x++) {
        const t = s[x * 5] + s[x * 5 + 1] + s[x * 5 + 2] + s[x * 5 + 3] + s[x * 5 + 4];
        if (t > top) top = t;
      }
      const H = LOCI_H - 8, base = y + LOCI_H - 4;
      const stacks = [[], [], [], [], []];
      for (let x = 0; x < NB; x++) {
        let yy = base;
        for (const k of [1, 2, 3, 4, 0]) {
          const v = s[x * 5 + k];
          if (!v) continue;
          const h = (v / top) * H;
          stacks[k].push(ox + x * bp, yy - h, Math.min(bp, W - x * bp), h);
          yy -= h;
        }
      }
      stacks.forEach((xs, k) => p.rects(carriedColor(k, th), xs));
      p.text(group3(top) + (bp > 1 ? " per " + bp + " px" : ""), ox + 3, y + 8, { color: th.muted, size: 9 });
    }
    p.unclip();
  }

  function drawTrack(p, scene, t, W, y) {
    const th = scene.theme, ox = scene.gutter, ds = scene.ds, v = scene.view;
    const genome = ds.genomes[t.genome];
    const label = t.name.length > 16 ? t.name.slice(0, 15) + "…" : t.name;
    p.text(label, ox - 8, y + TRACK_H / 2, { color: th.fg, size: 11, align: "right" });
    p.clip(ox, y, W, TRACK_H);
    const segs = segments(genome, v.seq, v.from, v.to);
    const bpp = (v.to - v.from) / W;
    const items = [];
    let top = 0;
    for (const seg of segs) {
      const ci = t.chunkOfSeq[seg.s];
      if (ci < 0) continue;
      const ch = ds.chunkNow("t", t.index, ci, scene.onload);
      if (!ch) continue;
      const from1 = Math.floor(seg.a) + 1;
      const [lo, hi] = ch.rowsIn(seg.s, from1, Math.ceil(seg.b));
      for (let r = lo; r < hi; r++) {
        const s = ch.start[r], e = s + ch.len[r] - 1;
        if (e < from1) continue;
        const x0 = (seg.x0 + s - 1 - v.from) / bpp, x1 = (seg.x0 + e - v.from) / bpp;
        const val = t.kind === "signal" ? ch.value[r] : 1;
        items.push([x0, x1, val, ch, r]);
        if (val > top) top = val;
      }
    }
    if (t.kind === "signal" || items.length > W / 2) {
      // bars: per pixel the largest value (a signal) or the count of features
      const col = new Float64Array(W);
      for (const [x0, x1, val] of items) {
        const a = Math.max(0, Math.floor(x0)), b = Math.min(W - 1, Math.floor(Math.max(x0, x1 - 1e-6)));
        for (let x = a; x <= b; x++) col[x] = t.kind === "signal" ? Math.max(col[x], val) : col[x] + 1;
      }
      let m = 0;
      for (let x = 0; x < W; x++) m = Math.max(m, col[x]);
      const xs = [];
      for (let x = 0; x < W; x++)
        if (col[x] > 0) {
          const h = (col[x] / (m || 1)) * (TRACK_H - 6);
          xs.push(ox + x, y + TRACK_H - 3 - h, 1, h);
        }
      p.rects(th.muted, xs);
      p.text(t.kind === "signal" ? trim(m.toPrecision(3)) : group3(m) + "/px", ox + 3, y + 7, { color: th.muted, size: 9 });
    } else {
      for (const [x0, x1, , ch, r] of items) {
        const w = Math.max(1, x1 - x0);
        p.rect(ox + x0, y + 8, w, TRACK_H - 22, th.muted);
        const strand = ch.strand[r];
        if (w > 10 && strand) {
          const cy = y + 8 + (TRACK_H - 22) / 2;
          for (let ax = ox + x0 + 6; ax < ox + x0 + w - 4; ax += 12) {
            const d = strand === 1 ? 3 : -3;
            p.line(ax - d, cy - 3, ax, cy, th.bg, 1);
            p.line(ax - d, cy + 3, ax, cy, th.bg, 1);
          }
        }
        const name = ch.names.length ? ch.names[ch.name[r]] : "";
        if (name && textWidth(name, 9) < Math.max(w, 80))
          p.text(name, ox + x0 + w / 2, y + TRACK_H - 6, { color: th.fg, size: 9, align: "center" });
      }
    }
    p.unclip();
  }

  const TIER_OPACITY = [0.35, 0.5, 0.75, 1, 1];

  function drawRows(p, scene, col, binned, W, y0, micro) {
    const ds = scene.ds, th = scene.theme, ox = scene.gutter, rows = scene.rows, rowH = scene.rowH;
    const set = scene.settings;
    const groups = groupColors(ds);
    rows.forEach((g, k) => {
      const y = y0 + k * rowH;
      if (k % 2 === 1) p.rect(ox, y, W, rowH, th.band);
      const label = ds.labels[g];
      const bold = g === scene.g;
      const size = Math.min(11, Math.max(8, rowH - 3));
      p.text(label, ox - 8, y + rowH / 2, { color: th.fg, size, weight: bold ? "bold" : "normal", align: "right" });
      if (bold) p.poly([ox - 6, y + rowH / 2 - 3, ox - 2, y + rowH / 2, ox - 6, y + rowH / 2 + 3], th.accent);
      const grp = ds.genomes[g].group;
      if (grp && groups.has(grp)) p.rect(2, y + 1, 4, rowH - 2, groups.get(grp));
    });
    p.clip(ox, y0, W, rows.length * rowH);
    // faint gridlines at the ruler's ticks
    const v = scene.view, span = v.to - v.from;
    if (v.seq >= 0) {
      const step = niceStep(span, W / 90);
      const xs = [];
      for (let t = Math.ceil(v.from / step) * step; t <= v.to; t += step)
        xs.push(ox + ((t - v.from) / span) * W, y0, 1, rows.length * rowH);
      p.rects(th.grid, xs);
    }
    const pad = rowH >= 10 ? 1 : 0;
    if (micro) {
      const order = Array.from(col.i.keys()).sort((a, b) => (col.x1[b] - col.x0[b]) - (col.x1[a] - col.x0[a]));
      const fills = new Map();
      const add = (color, op, x, y, w, h) => {
        const key = color + "|" + op;
        if (!fills.has(key)) fills.set(key, []);
        fills.get(key).push(x, y, w, h);
      };
      const letters = [];
      // a letter only where no smaller locus, drawn later, covers the column's middle
      const bare = new Uint8Array(order.length);
      if (set.letters && rowH >= 10) {
        order.forEach((j, q) => {
          if (col.x1[j] - col.x0[j] < 10) return;
          const x = (col.x0[j] + col.x1[j]) / 2;
          let ok = 1;
          for (let q2 = q + 1; q2 < order.length && ok; q2++) {
            const j2 = order[q2];
            if (col.x0[j2] <= x + 5 && Math.max(col.x1[j2], col.x0[j2] + 2) >= x - 5) ok = 0;
          }
          bare[q] = ok;
        });
      }
      for (let q = 0; q < order.length; q++) {
        const j = order[q];
        const i = col.i[j];
        const x0 = ox + col.x0[j], w = Math.max(2, col.x1[j] - col.x0[j]);
        rows.forEach((g, k) => {
          const code = ds.state(i, g);
          const letter = ds.letter(code);
          const full = stateColor(letter, th);
          // weaker calls in a paler colour, opaque, so overlapping loci never blend
          const color = set.shadeTier && TIER_OPACITY[ds.tier(i, g)] < 1 ? pale(full, TIER_OPACITY[ds.tier(i, g)], th)
            : full;
          add(color, 1, x0, y0 + k * rowH + pad, w, rowH - 2 * pad);
          if (bare[q]) letters.push([letter, x0 + w / 2, y0 + k * rowH + rowH / 2, color]);
        });
      }
      for (const [key, xs] of fills) {
        const [color, op] = key.split("|");
        p.rects(color, xs, parseFloat(op));
      }
      // letters left to right, one per 10 px in each row, so neighbours never overprint
      letters.sort((a, b) => a[2] - b[2] || a[1] - b[1]);
      let lastY = NaN, lastX = -Infinity;
      for (const [letter, x, y, color] of letters) {
        if (y === lastY && x - lastX < 10) continue;
        lastY = y;
        lastX = x;
        p.text(letter, x, y, { color: textOn(color), size: Math.min(10, rowH - 3), align: "center" });
      }
    } else {
      const c = binned.counts, R = rows.length, NB = binned.W, bp = binned.binPx;
      const mode = set.rowMode || "composition";
      const rp = scene.ramps;
      const cols = new Map();
      const add = (color, x, y, w, h) => {
        if (!cols.has(color)) cols.set(color, []);
        cols.get(color).push(x, y, w, h);
      };
      const cP = STATE_COLORS.P, cA = STATE_COLORS.E, cM = th.missing;
      for (let k = 0; k < R; k++) {
        const y = y0 + k * rowH + pad, H = rowH - 2 * pad;
        for (let x = 0; x < NB; x++) {
          const o = (x * R + k) * 5;
          const nP = c[o], nA = c[o + 1], nM = c[o + 2];
          const t = nP + nA + nM;
          if (!t) continue;
          const px = ox + x * bp, w = Math.min(bp, W - x * bp);
          if (mode === "composition") {
            const hP = (nP / t) * H, hA = (nA / t) * H;
            if (nP) add(cP, px, y + H - hP, w, hP);
            if (nA) add(cA, px, y + H - hP - hA, w, hA);
            if (nM) add(cM, px, y, w, H - hP - hA);
          } else if (mode === "presence") {
            add(nP + nA ? rp.pres[Math.round((nP / (nP + nA)) * 63)] : cM, px, y, w, H);
          } else {
            const both = c[o + 4];
            add(both ? rp.diff[Math.round((c[o + 3] / both) * 63)] : cM, px, y, w, H);
          }
        }
      }
      for (const [color, xs] of cols) p.rects(color, xs);
    }
    p.unclip();
  }

  function groupColors(ds) {
    const out = new Map();
    for (const g of ds.genomes) if (g.group && !out.has(g.group)) out.set(g.group, GROUP_COLORS[out.size % 8]);
    return out.size > 1 ? out : new Map();
  }

  /* The selected locus: its span outlined across the parts drawn (it may be out of view). */
  function drawSelection(p, scene, col, W, part, L) {
    const ds = scene.ds;
    const c = ds.coordsNow(scene.sel, scene.g, scene.onload);
    if (!c) return;
    const genome = ds.genomes[scene.g], v = scene.view;
    const off = v.seq >= 0 ? (c.seq === v.seq ? 0 : NaN) : genome.offset[c.seq];
    if (Number.isNaN(off)) return;
    const bpp = (v.to - v.from) / W;
    const x0 = scene.gutter + (off + c.start - 1 - v.from) / bpp, x1 = scene.gutter + (off + c.end - v.from) / bpp;
    if (x1 < scene.gutter || x0 > scene.gutter + W) return;
    const w = Math.max(3, x1 - x0), xc = w > x1 - x0 ? (x0 + x1) / 2 - w / 2 : x0;
    const top = part === "body" ? 0 : RULER_H - 4;
    const bottom = part === "head" ? L.head : part === "body" ? L.body : L.head + L.body;
    p.clip(scene.gutter, 0, W, bottom);
    p.rect(xc, top, w, bottom - top, scene.theme.select);
    p.strokeRect(xc - 0.5, top + 0.5, w + 1, bottom - top - 1, scene.theme.accent, 1);
    p.unclip();
  }

  /* What is under plot pixel x of shown row k (k -1: the loci track): the locus (micro) or the bin's counts. */
  function hitTest(scene, col, x, k) {
    if (!col) return null;
    if (col.micro) {
      let best = -1, bestW = Infinity;
      for (let j = 0; j < col.count; j++) {
        const x0 = col.x0[j], x1 = Math.max(col.x1[j], x0 + 2);
        if (x >= x0 - 2 && x <= x1 + 2) {
          const w = x1 - x0;
          if (w < bestW) {
            best = j;
            bestW = w;
          }
        }
      }
      return best < 0 ? null : { locus: col.i[best], j: best };
    }
    if (!col.bins || x < 0 || x >= col.W) return null;
    const NB = col.bins.W, bp = col.bins.binPx, b = Math.floor(x / bp);
    if (b >= NB) return null;
    if (k < 0) {
      const s = col.bins.summary;
      return { bin: b, binPx: bp, carried: Array.from(s.subarray(b * 5, b * 5 + 5)) };
    }
    const o = (b * col.bins.R + k) * 5;
    return { bin: b, binPx: bp, counts: Array.from(col.bins.counts.subarray(o, o + 5)) };
  }

  // ------------------------------------------------------------------ tracks opened in the page

  /* A track from a file's text (GFF3, BED or bedGraph, by `format`), in genome g's coordinates, the rules of
     tracks.py: GFF3 features without a Parent, named by Name, else ID, else type; BED and bedGraph shifted from
     0-based half-open (an empty interval covers the base after it). Rows on sequences genome g lacks are counted
     in `dropped`; a malformed line throws an Error naming it. Returns {track, dropped}; the track is added to the
     dataset, its one data file already loaded. */
  function addTrack(ds, g, name, text, format) {
    const genome = ds.genomes[g];
    const rows = [];
    let dropped = 0, n = 0;
    const kind = format === "bedgraph" ? "signal" : "features";
    for (const line of text.split(/\r?\n/)) {
      n++;
      if (format === "gff3" && line.startsWith("##FASTA")) break;
      if (!line.trim() || line[0] === "#" || line.startsWith("track") || line.startsWith("browser")) continue;
      const f = line.split("\t");
      let chrom, s, e, strand = 0, label = "", value = NaN, type = "";
      if (format === "gff3") {
        if (f.length < 9) throw new Error(name + ": line " + n + ": a GFF3 line has 9 columns");
        const attrs = {};
        for (const kv of f[8].split(";")) {
          const k = kv.indexOf("=");
          if (k > 0) attrs[kv.slice(0, k)] = kv.slice(k + 1);
        }
        if ("Parent" in attrs) continue;
        chrom = decodeURIComponent(f[0]);
        s = Number(f[3]);
        e = Number(f[4]);
        strand = f[6] === "+" ? 1 : f[6] === "-" ? 2 : 0;
        label = decodeURIComponent(attrs.Name || attrs.ID || f[2]);
        type = f[2];
      } else {
        if (f.length < (format === "bedgraph" ? 4 : 3))
          throw new Error(name + ": line " + n + ": too few columns for " + format);
        chrom = f[0];
        s = Number(f[1]) + 1;
        e = Math.max(Number(f[2]), s);
        if (format === "bedgraph") value = Number(f[3]);
        else {
          label = f[3] || "";
          strand = f[5] === "+" ? 1 : f[5] === "-" ? 2 : 0;
        }
      }
      if (!(Number.isInteger(s) && Number.isInteger(e) && s >= 1 && s <= e) ||
          (format === "bedgraph" && !Number.isFinite(value)))
        throw new Error(name + ": line " + n + ": not an interval" + (format === "bedgraph" ? " and a value" : ""));
      const seq = genome.seqIndex.get(chrom);
      if (seq === undefined) {
        dropped++;
        continue;
      }
      rows.push([seq, s, e, strand, label, type, value]);
    }
    rows.sort((a, b) => a[0] - b[0] || a[1] - b[1] || a[2] - b[2]);
    const nseq = genome.seqids.length, R = rows.length;
    const start = new Uint32Array(R), len = new Uint32Array(R), strandA = new Uint8Array(R);
    const nameA = new Uint32Array(R), typeA = new Uint32Array(R), valueA = new Float32Array(R);
    const names = [], types = [], nameIx = new Map(), typeIx = new Map();
    const offsets = new Array(nseq + 1).fill(0), maxlen = new Array(nseq).fill(0);
    rows.forEach(([seq, s, e, st, label, type, value], r) => {
      start[r] = s;
      len[r] = e - s + 1;
      strandA[r] = st;
      if (!nameIx.has(label)) nameIx.set(label, names.push(label) - 1);
      if (!typeIx.has(type)) typeIx.set(type, types.push(type) - 1);
      nameA[r] = nameIx.get(label);
      typeA[r] = typeIx.get(type);
      valueA[r] = value;
      offsets[seq + 1]++;
      maxlen[seq] = Math.max(maxlen[seq], e - s + 1);
    });
    for (let s = 0; s < nseq; s++) offsets[s + 1] += offsets[s];
    const chunkName = "user" + ds.tracks.length + ":" + name;
    const ch = new Chunk({ cols: { start, len, strand: strandA, name: nameA, type: typeA, value: valueA },
      info: { seq0: 0, seq1: nseq, offsets, maxlen, names: kind === "features" ? names : [], types } });
    const track = { name, genome: g, kind, rows: R, chunks: [{ name: chunkName, seq0: 0, seq1: nseq, rows: R }],
      index: ds.tracks.length, chunkOfSeq: new Int32Array(nseq), opened: true };
    ds.tracks.push(track);
    ds.ready.set(chunkName, ch);
    ds.cache.set(chunkName, Promise.resolve(ch));
    return { track, dropped };
  }

  /* A track file's format from its name: gff3, bed or bedgraph; null for any other. */
  function trackFormat(name) {
    const low = name.toLowerCase().replace(/\.gz$/, "");
    if (/\.(gff3|gff)$/.test(low)) return "gff3";
    if (/\.bed$/.test(low)) return "bed";
    if (/\.(bedgraph|bg)$/.test(low)) return "bedgraph";
    return null;
  }

  // ------------------------------------------------------------------ legend

  const CARRIED_LABELS = { all: "carried by all", some: "by some", one: "by one", none: "by none",
    unresolved: "unresolved" };

  /* The legend of the view as drawn: [{color, label} | {ramp: [colors], left, right} | {sep: true}]. */
  function legendItems(scene, micro) {
    const ds = scene.ds, th = scene.theme, out = [];
    const mode = (scene.settings && scene.settings.rowMode) || "composition";
    if (micro) {
      for (const a of ds.used) out.push({ color: stateColor(a, th), label: a + " " + (ds.meta.states[a] || "") });
    } else if (mode === "composition") {
      out.push({ color: STATE_COLORS.P, label: "present" }, { color: STATE_COLORS.E, label: "absent" },
        { color: th.missing, label: "missing" });
    } else if (mode === "presence") {
      const r = scene.ramps.pres;
      out.push({ ramp: [r[0], r[32], r[63]], left: "absent", right: "present" });
    } else {
      const r = scene.ramps.diff;
      out.push({ ramp: [r[0], r[32], r[63]], left: "as " + ds.labels[scene.g], right: "differs" });
    }
    out.push({ sep: true });
    for (const k of ["all", "some", "one", "none"]) out.push({ color: CARRIED_COLORS[k], label: CARRIED_LABELS[k] });
    return out;
  }

  /* The legend drawn at (x, y) within width maxW; returns its height. */
  function drawLegend(p, items, x, y, maxW, th) {
    const size = 10, h = 14;
    let cx = x, cy = y;
    for (const it of items) {
      const w = it.sep ? 10 : it.ramp ? 70 + textWidth(it.left + it.right, size) + 16 : 14 + textWidth(it.label, size) + 12;
      if (cx + w > x + maxW && cx > x) {
        cx = x;
        cy += h + 4;
      }
      if (it.sep) {
        cx += 10;
        continue;
      }
      if (it.ramp) {
        p.text(it.left, cx, cy + h / 2, { color: th.muted, size });
        cx += textWidth(it.left, size) + 4;
        for (let j = 0; j < 35; j++) {
          const t = j / 34;
          const c = t < 0.5 ? mix(it.ramp[0], it.ramp[1], t * 2) : mix(it.ramp[1], it.ramp[2], (t - 0.5) * 2);
          p.rect(cx + j * 2, cy + 2, 2.2, h - 4, c);
        }
        cx += 74;
        p.text(it.right, cx, cy + h / 2, { color: th.muted, size });
        cx += textWidth(it.right, size) + 12;
      } else {
        p.rect(cx, cy + 2, 10, 10, it.color);
        p.text(it.label, cx + 14, cy + h / 2, { color: th.fg, size });
        cx += 14 + textWidth(it.label, size) + 12;
      }
    }
    return cy - y + h;
  }

  return { FORMAT, Store, Dataset, Chunk, parseContainer, gunzip, b64bytes, unvarint, lowerBound, upperBound,
    classTable, applyFilters, familyMatcher, segments, collect, bins, niceStep, fmtTick, fmtSpan, group3, parseBp,
    parseQuery, findSeq, STATE_COLORS, CARRIED, CARRIED_COLORS, THEMES, ramps, mix, textOn, stateColor,
    CanvasPainter, SvgPainter, render, layout, hitTest, groupColors, DEFAULT_SETTINGS, DEFAULT_FILTERS,
    PRESENT, ABSENT, MISSING, RULER_H, LOCI_H, TRACK_H, TIER_OPACITY, legendItems, drawLegend, textWidth,
    CARRIED_LABELS, addTrack, trackFormat, binWidth };
});
