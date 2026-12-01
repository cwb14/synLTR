"""synltr view: the genome browser of a genotype run, written as a page and its data files.

Input: the run folder's loci.tsv, and its manifest.json for each genome's FASTA index (sequence names and
lengths), group and role. Without a manifest, or without a genome's index, the sequences are the ones the loci
name and each one's length is its furthest locus end (a warning says so).

Output, a folder (default RUN/view):
  index.html          the viewer: its code, styles and the run's description (genomes, sequences, data files)
  data/loci.js        every locus: attributes, each genome's state and tier, and which data file holds its
                      coordinates in each genome
  data/g<G>_c<C>.js   genome G's loci (genomes in sheet order, from 0) on a run of its sequences in index order,
                      sorted by position: one data file per large chromosome, many small scaffolds per file; the
                      browser reads only those it shows
  data/t<T>_c<C>.js   the extra tracks (--track), cut alike
With --single-file, one HTML file (default RUN/view.html) holds all of these. Data files are pack.py containers;
their columns are described where they are made (_genome_chunks, _loci_chunk, _track_chunks).
Nothing else in the output folder is touched: a rerun replaces index.html and the data files of this naming.
"""
from __future__ import annotations

import html
import json
import logging
import re
from importlib import resources
from pathlib import Path

import numpy as np

from synltr.base.checkpoint import atomic_write
from synltr.base.constants import MANIFEST, PROGRAM
from synltr.base.log import UsageError
from synltr.calls.manifest import manifest_samples, read_manifest
from synltr.calls.states import ALLELE_NAMES, ALLELES, FLAGS
from synltr.io.samples import Sample
from synltr.io.seqio import read_fai

from .pack import chunk_js, fit_unsigned, pack
from .read import STRANDS, TIERS, Loci, header_labels, read_loci, read_names
from .tracks import Track, read_track

log = logging.getLogger("synltr.view")

FORMAT = 1  # the data's layout version, which core.js checks
CHUNK_ROWS = 65536  # target rows per data file (a chromosome may exceed it; it is never split)
_STALE = re.compile(r"^(loci|[gt]\d+_c\d+)\.js$")
_ASSETS = ("template.html", "viewer.css", "core.js", "ui.js")


def main(args) -> int:
    run = Path(args.run)
    loci_path = run / "loci.tsv"
    if not loci_path.is_file():
        raise UsageError(f"{run} holds no loci.tsv: synltr view shows the loci of a synltr genotype run on "
                         "assemblies")
    labels = header_labels(loci_path)
    samples = _samples(run, labels)
    tracks = _track_specs(args.track or [], labels)
    names_path = getattr(args, "names", None)
    if names_path is not None and not Path(names_path).is_file():
        raise UsageError(f"--names {names_path}: no such file")
    single = bool(args.single_file)
    out = Path(args.outdir) if args.outdir is not None else run / ("view.html" if single else "view")
    if single and out.is_dir():
        raise UsageError(f"{out} is a folder: with --single-file, -o names the HTML file to write")
    if not single and out.exists() and not out.is_dir():
        raise UsageError(f"{out} is a file: -o names the folder to write (or add --single-file)")
    fais = {g: _fai(samples.get(g)) for g in labels}
    lacking = [g for g in labels if fais[g] is None]
    if lacking:
        log.warning("no FASTA index for %s: their sequences are those the loci name, each as long as its "
                    "furthest locus", ", ".join(lacking))
    log.info("reading %s (%d genomes)", loci_path, len(labels))
    loci = read_loci(loci_path, fais)
    log.info("%d loci read; packing the data files", loci.n)
    chunks: dict[str, bytes] = {}
    genomes = []
    where = np.zeros(loci.state.shape, dtype=np.uint32)
    for g, label in enumerate(labels):
        files = _genome_chunks(loci, g, where, chunks)
        s = samples.get(label)
        genomes.append({"label": label, "group": s.group if s else None, "role": s.role if s else None,
                        "seqids": loci.seqids[label], "lengths": loci.lengths[label], "indexed": loci.indexed[label],
                        "rows": int(sum(f["rows"] for f in files)), "chunks": files})
        log.debug("%s: %d loci with coordinates in %d data file(s)", label, genomes[-1]["rows"], len(files))
    names = None
    if names_path is not None:
        names = read_names(Path(names_path), loci)
        named = int(np.count_nonzero(names[0]))
        if not named:
            raise UsageError(f"--names {names_path}: no lid in it is a locus of {loci_path}")
        log.info("%d loci named from %s", named, names_path)
        if names[2]:
            log.warning("%s: %d row(s) name no locus of the run", names_path, names[2])
    chunks["loci"] = _loci_chunk(loci, where, names)
    track_meta = []
    for t, (label, path) in enumerate(tracks):
        track = read_track(path, loci.seqids[label])
        if track.dropped:
            log.warning("%s: %d row(s) on sequences %s does not have were left out", path, track.dropped, label)
        track_meta.append({"name": track.name, "genome": labels.index(label), "kind": track.kind,
                           "rows": len(track.start), "chunks": _track_chunks(track, t, len(loci.seqids[label]),
                                                                             chunks)})
    meta = {"format": FORMAT, "program": PROGRAM, "title": args.title or _title(run), "run": str(run.resolve()),
            "n": loci.n, "alleles": ALLELES, "states": ALLELE_NAMES, "flags": FLAGS, "tiers": list(TIERS),
            "strands": list(STRANDS), "genomes": genomes, "tracks": track_meta,
            "names": Path(names_path).name if names_path is not None else None}
    page = render_page(meta, chunks if single else None)
    total = sum(len(c) for c in chunks.values())
    if single:
        out.parent.mkdir(parents=True, exist_ok=True)
        atomic_write(out, page)
        log.info("wrote %s (%.1f MB): open it in a web browser", out, len(page.encode()) / 1e6)
    else:
        data = out / "data"
        data.mkdir(parents=True, exist_ok=True)
        for old in data.iterdir():
            if _STALE.match(old.name):
                old.unlink()
        for name, payload in chunks.items():
            atomic_write(data / f"{name}.js", chunk_js(name, payload))
        atomic_write(out / "index.html", page)
        log.info("wrote %s and %d data files (%.1f MB): open index.html in a web browser", out / "index.html",
                 len(chunks), total * 4 / 3 / 1e6)
    return 0


def _title(run: Path) -> str:
    """The run folder's last two names (a run folder is often called out or genotype)."""
    full = run.resolve()
    return f"{full.parent.name}/{full.name}" if full.parent.name else full.name


def _samples(run: Path, labels: tuple[str, ...]) -> dict[str, Sample]:
    if not (run / MANIFEST).is_file():
        log.warning("%s has no %s", run, MANIFEST)
        return {}
    doc = read_manifest(run, "rerun synltr genotype")
    samples = {s.label: s for s in manifest_samples(doc)}
    if tuple(samples) != labels:
        raise UsageError(f"{run}: loci.tsv's genomes ({', '.join(labels)}) are not those of its {MANIFEST} "
                         f"({', '.join(samples) or 'none'}): the files come from different runs")
    return samples


def _fai(sample: Sample | None) -> dict[str, int] | None:
    """The genome's FASTA index (name -> length), or None when there is none to read."""
    if sample is None or sample.fasta is None:
        return None
    fasta = Path(sample.fasta)
    fai = fasta if fasta.suffix == ".fai" else Path(f"{fasta}.fai")
    if not fai.is_file():
        return None
    try:
        return read_fai(fai)
    except (OSError, ValueError) as exc:
        log.warning("cannot read %s (%s)", fai, exc)
        return None


def _track_specs(specs: list[str], labels: tuple[str, ...]) -> list[tuple[str, Path]]:
    out = []
    for spec in specs:
        label, sep, path = spec.partition("=")
        if not sep or not path:
            raise UsageError(f"--track {spec!r}: expected LABEL=FILE")
        if label not in labels:
            raise UsageError(f"--track {spec!r}: {label!r} is not a genome of the run ({', '.join(labels)})")
        if not Path(path).is_file():
            raise UsageError(f"--track {spec!r}: no such file")
        out.append((label, Path(path)))
    return out


def seq_groups(per_seq: np.ndarray, target: int = CHUNK_ROWS) -> list[tuple[int, int]]:
    """Runs [s0, s1) of consecutive sequences, each run's rows (per_seq) adding up to about `target`: a run closes
    before a sequence that would take it past `target`, so a sequence larger than `target` stands alone."""
    groups, s0, acc = [], 0, 0
    for s, rows in enumerate(per_seq.tolist()):
        if s > s0 and acc + rows > target:
            groups.append((s0, s))
            s0, acc = s, 0
        acc += rows
    if len(per_seq):
        groups.append((s0, len(per_seq)))
    return groups


def _genome_chunks(loci: Loci, g: int, where: np.ndarray, chunks: dict[str, bytes]) -> list[dict]:
    """Genome g's data files. Columns (rows: the loci with coordinates in g, sorted by sequence, start, end):
    locus (row in loci.tsv, 0-based; delta), start (1-based; delta), len (end - start + 1), strand (STRANDS
    index), k (float32, NaN none), flags (index in the flags words), eid (0 none, 1 the member element named by
    its coordinates, 2 + i the i-th name in info.eids). info: seq0, seq1 (the file's sequences [seq0, seq1)),
    offsets (each sequence's first row, then the row count), maxlen (each sequence's longest locus span), eids.
    Sets where[locus, g] to the file's number + 1."""
    label = loci.labels[g]
    rows = np.flatnonzero(loci.seq[:, g] >= 0)
    seq, start, end = loci.seq[rows, g], loci.start[rows, g], loci.end[rows, g]
    order = np.lexsort((rows, end, start, seq))
    rows, seq, start, end = rows[order], seq[order], start[order], end[order]
    nseq = len(loci.seqids[label])
    bounds = np.searchsorted(seq, np.arange(nseq + 1), side="left")
    lens = (end.astype(np.int64) - start + 1)
    files = []
    for c, (s0, s1) in enumerate(seq_groups(np.diff(bounds), CHUNK_ROWS)):
        a, b = int(bounds[s0]), int(bounds[s1])
        r = rows[a:b]
        eid = loci.eid[r, g].astype(np.int64)
        extra = np.flatnonzero(eid >= 2)
        names = [loci.eids[int(eid[j]) - 2] for j in extra]
        eid[extra] = 2 + np.arange(len(extra))
        maxlen = [int(lens[bounds[s]:bounds[s + 1]].max()) if bounds[s + 1] > bounds[s] else 0
                  for s in range(s0, s1)]
        name = f"g{g}_c{c}"
        chunks[name] = pack({
            "locus": (r.astype(np.uint32), "delta"),
            "start": (start[a:b].astype(np.uint32), "delta"),
            "len": (fit_unsigned(lens[a:b]), "raw"),
            "strand": (loci.strand[r, g], "raw"),
            "k": (loci.k[r, g], "raw"),
            "flags": (fit_unsigned(loci.flags[r, g]), "raw"),
            "eid": (fit_unsigned(eid), "raw"),
        }, {"seq0": s0, "seq1": s1, "offsets": (bounds[s0:s1 + 1] - a).tolist(), "maxlen": maxlen, "eids": names})
        where[r, g] = c + 1
        files.append({"name": name, "seq0": s0, "seq1": s1, "rows": b - a})
    return files


def _loci_chunk(loci: Loci, where: np.ndarray, names: tuple[np.ndarray, list[str], int] | None = None) -> bytes:
    """data/loci.js. Columns, one row per locus in loci.tsv order: family, superfamily, clade, tsd, flags (indexes
    in info.words[column], "." 0), length, ltr_len (0 none), discovery (bitsets: genome g at byte g // 8, bit
    g % 8), st (n x G: state code | tier code << 4, read.py's codes), where (n x G: the number + 1 of genome g's
    data file that holds the locus, 0 none); with --names, name (index in info.words["name"], "." 0). info: words,
    lids (null when L0000001... in row order)."""
    cols = {c: (fit_unsigned(loci.attrs[c]), "raw") for c in ("family", "superfamily", "clade", "tsd", "flags")}
    cols["length"] = (fit_unsigned(loci.attrs["length"]), "raw")
    cols["ltr_len"] = (fit_unsigned(loci.attrs["ltr_len"]), "raw")
    cols["discovery"] = (loci.discovery, "raw")
    cols["st"] = ((loci.state | (loci.tier << 4)).astype(np.uint8), "raw")
    cols["where"] = (fit_unsigned(where), "raw")
    words = dict(loci.words)
    if names is not None:
        cols["name"] = (fit_unsigned(names[0]), "raw")
        words["name"] = names[1]
    return pack(cols, {"words": words, "lids": loci.lids})


def _track_chunks(track: Track, t: int, nseq: int, chunks: dict[str, bytes]) -> list[dict]:
    """A track's data files, cut as a genome's. Columns: start (delta), len, strand, then for features name and
    type (indexes in info.names, info.types), for a signal value (float32). info: seq0, seq1, offsets, maxlen."""
    bounds = np.searchsorted(track.seq, np.arange(nseq + 1), side="left")
    lens = track.end - track.start + 1
    files = []
    for c, (s0, s1) in enumerate(seq_groups(np.diff(bounds), CHUNK_ROWS)):
        a, b = int(bounds[s0]), int(bounds[s1])
        if a == b:
            continue
        cols = {"start": (track.start[a:b].astype(np.uint32), "delta"), "len": (fit_unsigned(lens[a:b]), "raw"),
                "strand": (track.strand[a:b], "raw")}
        info = {"seq0": s0, "seq1": s1, "offsets": (bounds[s0:s1 + 1] - a).tolist(),
                "maxlen": [int(lens[bounds[s]:bounds[s + 1]].max()) if bounds[s + 1] > bounds[s] else 0
                           for s in range(s0, s1)]}
        if track.kind == "features":
            book: dict[str, int] = {}
            types: dict[str, int] = {}
            cols["name"] = (fit_unsigned(np.fromiter((book.setdefault(x, len(book)) for x in track.names[a:b]),
                                                     dtype=np.int64, count=b - a)), "raw")
            cols["type"] = (fit_unsigned(np.fromiter((types.setdefault(x, len(types)) for x in track.types[a:b]),
                                                     dtype=np.int64, count=b - a)), "raw")
            info["names"], info["types"] = list(book), list(types)
        else:
            cols["value"] = (track.value[a:b], "raw")
        name = f"t{t}_c{c}"
        chunks[name] = pack(cols, info)
        files.append({"name": name, "seq0": s0, "seq1": s1, "rows": b - a})
    return files


def _asset(name: str) -> str:
    return resources.files("synltr.view").joinpath("assets", name).read_text(encoding="utf-8")


def _script_json(doc) -> str:
    """JSON that is safe inside a <script> element."""
    return json.dumps(doc, separators=(",", ":"), allow_nan=False).replace("<", "\\u003c")


def render_page(meta: dict, chunks: dict[str, bytes] | None) -> str:
    """index.html: the template with the styles, the code and `meta` in place; with `chunks` (single file) every
    data file inline as a script element of its own."""
    template, css, core, ui = (_asset(a) for a in _ASSETS)
    inline = "" if chunks is None else "".join(f"<script>{chunk_js(n, c)}</script>\n" for n, c in chunks.items())
    meta = {**meta, "inline": chunks is not None}
    parts = {"{{TITLE}}": html.escape(meta["title"]), "/*{{CSS}}*/": css, "/*{{CORE}}*/": core, "/*{{UI}}*/": ui,
             "{{META}}": _script_json(meta), "<!--{{CHUNKS}}-->": inline}
    out = template
    for key, value in parts.items():
        if out.count(key) != 1:
            raise RuntimeError(f"template.html holds {out.count(key)} copies of {key}")
        out = out.replace(key, value)
    return out
