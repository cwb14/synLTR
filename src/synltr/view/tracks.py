"""Extra feature tracks for the viewer, each in one genome's coordinates (`synltr view --track LABEL=FILE`).

Formats, by the file's extension (optionally .gz):
  .gff3 .gff   GFF3, 1-based closed: every feature without a Parent (genes, not their exons), named by its Name,
               else its ID, else its type; a ##FASTA section ends the features
  .bed         BED, 0-based half-open: chrom, start, end, then optional name and strand (score and blocks unused)
  .bedgraph .bg  bedGraph, 0-based half-open: chrom, start, end, value

Returned as a Track: rows sorted by (sequence index in the genome's sequences, start, end), coordinates 1-based
closed whatever the format. Rows on sequences the genome does not have are dropped and counted; comment, header
("track", "browser") and blank lines are skipped; a malformed line is a UsageError naming the file and the line.
"""
from __future__ import annotations

import gzip
from dataclasses import dataclass
from pathlib import Path
from urllib.parse import unquote

import numpy as np

from synltr.base.log import UsageError

KINDS = {".gff3": "features", ".gff": "features", ".bed": "features", ".bedgraph": "signal", ".bg": "signal"}


@dataclass(eq=False, repr=False)
class Track:
    name: str
    kind: str              # "features" or "signal"
    seq: np.ndarray        # int32 sequence index
    start: np.ndarray      # int64, 1-based
    end: np.ndarray        # int64, closed
    strand: np.ndarray     # uint8: 0 ".", 1 "+", 2 "-" (signal: all 0)
    names: list[str]       # features: each row's name (signal: empty)
    types: list[str]       # features: each row's type (GFF3) or "" (signal: empty)
    value: np.ndarray      # float32 (features: all NaN)
    dropped: int           # rows on sequences the genome lacks


def track_kind(path: Path) -> tuple[str, str]:
    """(format, kind) of a track file from its extension: format gff3, bed or bedgraph."""
    name = path.name.lower().removesuffix(".gz")
    ext = Path(name).suffix
    if ext not in KINDS:
        raise UsageError(f"{path}: a track is .gff3, .gff, .bed, .bedgraph or .bg (optionally .gz)")
    fmt = {".gff3": "gff3", ".gff": "gff3", ".bed": "bed"}.get(ext, "bedgraph")
    return fmt, KINDS[ext]


def _open(path: Path):
    with open(path, "rb") as fh:
        gz = fh.read(2) == b"\x1f\x8b"
    return gzip.open(path, "rt", encoding="utf-8") if gz else open(path, encoding="utf-8")


_STRAND = {"+": 1, "-": 2}


def read_track(path: Path, seqids: list[str], name: str | None = None) -> Track:
    """The track in `path` on a genome whose sequences are `seqids` (module docstring)."""
    path = Path(path)
    fmt, kind = track_kind(path)
    index = {s: i for i, s in enumerate(seqids)}
    seq, start, end, strand, value, names, types = [], [], [], [], [], [], []
    dropped = 0
    with _open(path) as fh:
        for n, line in enumerate(fh, 1):
            if fmt == "gff3" and line.startswith("##FASTA"):
                break  # sequences follow, no more features
            if not line.strip() or line.startswith(("#", "track", "browser")):
                continue
            f = line.rstrip("\r\n").split("\t")
            row = _parse(fmt, f, path, n)
            if row is None:
                continue
            chrom, s, e, st, val, label, typ = row
            j = index.get(chrom)
            if j is None:
                dropped += 1
                continue
            seq.append(j)
            start.append(s)
            end.append(e)
            strand.append(st)
            value.append(val)
            names.append(label)
            types.append(typ)
    seq_a, start_a, end_a = (np.asarray(x, dtype=dt) for x, dt in ((seq, np.int32), (start, np.int64),
                                                                    (end, np.int64)))
    order = np.lexsort((end_a, start_a, seq_a))
    pick = order.tolist()
    return Track(name=name or path.name, kind=kind, seq=seq_a[order], start=start_a[order], end=end_a[order],
                 strand=np.asarray(strand, dtype=np.uint8)[order] if strand else np.zeros(0, dtype=np.uint8),
                 names=[names[i] for i in pick] if kind == "features" else [],
                 types=[types[i] for i in pick] if kind == "features" else [],
                 value=np.asarray(value, dtype=np.float32)[order] if value else np.zeros(0, dtype=np.float32),
                 dropped=dropped)


def _parse(fmt: str, f: list[str], path: Path, n: int):
    """(chrom, start, end, strand, value, name, type), 1-based closed; None for a row the track leaves out."""
    try:
        if fmt == "gff3":
            if len(f) < 9:
                raise ValueError("a GFF3 line has 9 columns")
            attrs = dict(kv.split("=", 1) for kv in f[8].split(";") if "=" in kv)
            if "Parent" in attrs:
                return None
            row = (unquote(f[0]), int(f[3]), int(f[4]), _STRAND.get(f[6], 0), np.nan,
                   unquote(attrs.get("Name") or attrs.get("ID") or f[2]), f[2])
        else:
            least = 4 if fmt == "bedgraph" else 3
            if len(f) < least:
                raise ValueError(f"a {fmt} line has at least {least} columns")
            s0, e0 = int(f[1]), int(f[2])
            e0 = s0 + 1 if e0 == s0 else e0  # an insertion point (empty interval) is drawn on the base after it
            if fmt == "bedgraph":
                row = (f[0], s0 + 1, e0, 0, float(f[3]), "", "")
            else:
                row = (f[0], s0 + 1, e0, _STRAND.get(f[5], 0) if len(f) > 5 else 0, np.nan,
                       f[3] if len(f) > 3 else "", "")
    except ValueError as exc:
        raise UsageError(f"{path}: line {n}: {exc}") from None
    if not 1 <= row[1] <= row[2]:
        raise UsageError(f"{path}: line {n}: the interval {row[0]}:{row[1]}-{row[2]} (1-based) is empty or negative")
    return row
