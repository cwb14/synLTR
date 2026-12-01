// Runs the viewer's core.js under Node on a written viewer folder; prints what test_core_js.py checks, as JSON.
// node core_check.cjs CORE_JS VIEW_DIR
"use strict";
const fs = require("fs");
const path = require("path");
const vm = require("vm");

const [corePath, dir] = process.argv.slice(2);
const C = require(corePath);
const html = fs.readFileSync(path.join(dir, "index.html"), "utf8");
const meta = JSON.parse(/<script type="application\/json" id="synltr-meta">([\s\S]*?)<\/script>/.exec(html)[1]);
const store = new C.Store(async (name) => {
  const text = fs.readFileSync(path.join(dir, "data", name + ".js"), "utf8");
  vm.runInNewContext(text, { synltrChunk: (n, d) => store.put(n, d) });
});

(async () => {
  const ds = new C.Dataset(meta, await store.get("loci"), store);
  const all = ds.labels.map((_, g) => g);
  const out = { n: ds.n, used: ds.used, calls: [], names: Array.from({ length: ds.n }, (_, i) => ds.nameOf(i)) };
  for (let i = 0; i < ds.n; i++) {
    const row = [ds.lid(i)];
    for (const g of all) {
      const c = await ds.coords(i, g);
      row.push([ds.letter(ds.state(i, g)), meta.tiers[ds.tier(i, g)],
        c && [c.seqid, c.start, c.end, c.strand, c.k, c.flags, c.eid]]);
    }
    out.calls.push(row);
  }
  const filt = C.applyFilters(ds, C.DEFAULT_SETTINGS, C.DEFAULT_FILTERS, all, 0);
  out.carriers = Array.from(filt.carriers);
  out.resolved = Array.from(filt.resolved);
  out.cls = Array.from(filt.cls);
  const passes = {};
  const cases = {
    family: [{}, { family: "fam1" }],
    regex: [{}, { family: "/^fam1$/" }],
    byname: [{}, { family: "/^alpha$/" }],
    polymorphic: [{}, { polymorphic: true }],
    backbone_absent: [{}, { backbone: "absent" }],
    carriers2: [{}, { carriersMin: 2, carriersMax: 2 }],
    length: [{}, { lenMin: 1000, lenMax: 5000 }],
    high_only: [{ minTier: 3 }, { polymorphic: true }],
    two_genomes: [{}, { polymorphic: true }, [0, 1]],
  };
  for (const [name, [set, f, shown]] of Object.entries(cases)) {
    const r = C.applyFilters(ds, Object.assign({}, C.DEFAULT_SETTINGS, set), Object.assign({}, C.DEFAULT_FILTERS, f),
      shown || all, 0);
    passes[name] = Array.from(r.mask);
  }
  out.passes = passes;
  // the whole first sequence of genome 0, 1000 pixels wide
  const genome = ds.genomes[0];
  for (let ci = 0; ci < genome.chunks.length; ci++) await ds.chunk("g", 0, ci);
  const view = { seq: 0, from: 0, to: genome.lengths[0] };
  const col = C.collect(ds, filt, 0, view, 1000);
  out.collect = { count: col.count, i: Array.from(col.i), x0: Array.from(col.x0), x1: Array.from(col.x1) };
  const b = C.bins(ds, filt, 0, all, col, 1000);
  out.bins = { counts: Array.from(b.counts), summary: Array.from(b.summary) };
  const b4 = C.bins(ds, filt, 0, all, col, 1000, 4);
  out.bins4 = { counts: Array.from(b4.counts), summary: Array.from(b4.summary), W: b4.W, binPx: b4.binPx };
  const bca = C.bins(ds, filt, 0, [2, 0], col, 1000, 4);  // rows other than the filtered ones: classes looked up
  out.binsCA = { counts: Array.from(bca.counts), summary: Array.from(bca.summary) };
  out.binWidth = [C.binWidth({}, 1000, 1000), C.binWidth({}, 10000, 1000), C.binWidth({}, 40000, 1000), C.binWidth({}, 10, 1000),
    C.binWidth({ binPx: 4 }, 10, 1000)];
  const allView = C.collect(ds, filt, 0, { seq: -1, from: 0, to: genome.total }, 1000);
  out.allCount = allView.count;
  // drawings: zoomed out, zoomed in, every sequence, with a selected locus
  const theme = C.THEMES.light;
  const svgs = {};
  const views = { macro: view, micro: { seq: 0, from: 0, to: 60000 }, all: { seq: -1, from: 0, to: genome.total } };
  for (const [name, v] of Object.entries(views)) {
    const scene = { ds, filt, g: 0, rows: all, view: v, width: 1100, gutter: 100, rowH: 14, theme,
      ramps: C.ramps(theme), settings: { rowMode: "composition", shadeTier: true, letters: true }, sel: col.i[0] };
    const L = C.layout(ds, scene);
    const p = new C.SvgPainter(1100, L.head + L.body, theme.bg);
    const drawn = C.render(p, scene, "all");
    const items = C.legendItems(scene, drawn.micro);
    C.drawLegend(p, items, 100, L.head + L.body, 1000, theme);
    svgs[name] = { svg: p.toString(), micro: drawn.micro, count: drawn.count };
  }
  out.svgs = svgs;
  // a regular expression with g or y matches every word alike
  out.regexG = ["fam1", "fam2", "fam1", "fam12", "FAM1"].map(C.familyMatcher("/fam1/g"));
  // tracks opened in the page
  const gff = "##gff-version 3\nchr2\ts\tgene\t50\t60\t.\t-\t.\tID=g2\n" +
    "chr1\ts\tgene\t10\t90\t.\t+\t.\tID=g1;Name=a%3Bb\nchr1\ts\texon\t10\t20\t.\t+\t.\tParent=g1\n" +
    "chrZ\ts\tgene\t1\t5\t.\t+\t.\tID=z\n##FASTA\n>chr1\nACGT\n";
  const opened = C.addTrack(ds, 0, "genes.gff3", gff, "gff3");
  const tch = await ds.chunk("t", opened.track.index, 0);
  out.opened = { rows: opened.track.rows, dropped: opened.dropped, kind: opened.track.kind,
    start: Array.from(tch.start), len: Array.from(tch.len), strand: Array.from(tch.strand),
    names: Array.from(tch.name, (j) => tch.names[j]), offsets: tch.offsets, rowsIn: [tch.rowsIn(0, 90, 200), tch.rowsIn(0, 91, 200)] };
  const bg = C.addTrack(ds, 1, "s.bg", "track x\nchr10\t0\t10\t1.5\nchr10\t20\t20\t-2\n", "bedgraph");
  const bch = await ds.chunk("t", bg.track.index, 0);
  out.openedSignal = { kind: bg.track.kind, start: Array.from(bch.start), len: Array.from(bch.len),
    value: Array.from(bch.value), offsets: bch.offsets };
  try {
    C.addTrack(ds, 0, "bad.bed", "chr1\tx\t5\n", "bed");
    out.badTrack = "accepted";
  } catch (e) {
    out.badTrack = e.message;
  }
  out.formats = ["a.gff3.gz", "b.BED", "c.bg", "d.txt"].map(C.trackFormat);
  // a genome where no locus has a position draws nothing, without failing
  out.emptySegments = C.segments({ seqids: [], lengths: [], offset: new Float64Array(1), total: 0 }, 0, 0, 10);
  // a data file that cannot load is tried once, its view redrawn once, and reported
  let calls = 0, redraws = 0;
  const store2 = new C.Store(async (name) => {
    if (name === "g0_c0") {
      calls++;
      throw new Error("gone");
    }
    const text = fs.readFileSync(path.join(dir, "data", name + ".js"), "utf8");
    vm.runInNewContext(text, { synltrChunk: (n, d) => store2.put(n, d) });
  });
  const ds2 = new C.Dataset(meta, await store2.get("loci"), store2);
  const pause = () => new Promise((r) => setTimeout(r, 30));
  let c2;
  for (let k = 0; k < 3; k++) {
    c2 = C.collect(ds2, filt, 0, view, 1000, () => redraws++);
    await pause();
  }
  out.failing = { calls, redraws, failed: c2.failed, pending: c2.pending, failures: ds2.failures() };
  const q = (s) => C.parseQuery(s, ds, 0);
  out.queries = {
    region: q("chr1:1,001-2k"), point: q("chr2:1500"), seq: q("CHR1"), lid: q("l0000003"), all: q("all"),
    other: q("B:chr10:1-100"), genome: q("C"), text: q("fam1"), bad: q("chr1:50-10"), missing: q("B:chrQ:1-5"),
    mb: q("chr1:0.5M-1.5Mb"),
  };
  out.ticks = [C.fmtTick(1500000, 500000), C.fmtTick(1250000, 250000), C.fmtTick(12500, 2500), C.fmtTick(950, 50),
    C.fmtSpan(1234567), C.fmtSpan(2500), C.fmtSpan(40), C.niceStep(1e6, 10), C.niceStep(30, 10)];
  process.stdout.write(JSON.stringify(out));
})().catch((e) => {
  process.stderr.write(String((e && e.stack) || e));
  process.exit(1);
});
