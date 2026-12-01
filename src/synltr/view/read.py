"""loci.tsv of a genotype run as compact arrays, read in blocks of rows (the text is never held whole).

Coordinates stay as loci.tsv writes them, 1-based closed. Per-genome arrays are (n loci, G genomes), genomes in
the file's order, and hold codes:

  state   1 + the letter's index in calls.states.ALLELES; 0 = "." (no state)
  tier    index in TIERS (".", low, medium, high, annot)
  seq     index in seqids[label] (the FASTA index's order when there is one, else the names seen in natural
          order: chr2 before chr10); -1 = no coordinates
  start   end: uint32 (0 when seq is -1)
  strand  index in STRANDS (".", "+", "-")
  k       float32 (NaN = none)
  flags   index in words["flags"] (each distinct flags field; "." is 0)
  eid     0 = none; 1 = "<label>|<seqid>:<start>-<end>" of the state's own coordinates, the name genotype gives a
          member element; 2 + i = eids[i], any other name

Per-locus columns (n,): family, superfamily, clade, tsd and flags as indexes in words[column] ("." is 0); length
and ltr_len as uint32 (0 = "."); discovery as bitsets (n, ceil(G / 8)) uint8, genome g at byte g // 8, bit g % 8.
lids is None when the lids are L0000001, L0000002, ... in row order (genotype writes them so), else the list.

A file that is not a loci.tsv of synltr genotype, or whose rows break its own format, is a UsageError naming the
file and the line.
"""
from __future__ import annotations

import logging
import re
from dataclasses import dataclass
from itertools import islice
from pathlib import Path

import numpy as np

from synltr.base.log import UsageError
from synltr.calls.states import ALLELES

log = logging.getLogger("synltr.view")

TIERS = (".", "low", "medium", "high", "annot")
STRANDS = (".", "+", "-")
ATTRS = ("lid", "family", "superfamily", "clade", "length", "ltr_len", "tsd", "discovery", "flags")
PER_GENOME = ("eid", "state", "tier", "seqid", "start", "end", "strand", "k", "flags")
WORDS = ("family", "superfamily", "clade", "tsd", "flags")  # the dictionary-coded columns ("flags": both kinds)
MAX_COORD = 2**32 - 1
_BLOCK = 4096  # rows per block: about 1 M field strings at 243 columns (26 genomes)
_STATE = {".": 0, **{a: i for i, a in enumerate(ALLELES, 1)}}
_TIER = {t: i for i, t in enumerate(TIERS)}
_STRAND = {s: i for i, s in enumerate(STRANDS)}
_DIGITS = re.compile(r"(\d+)")


@dataclass(eq=False, repr=False)
class Loci:
    """loci.tsv as arrays (module docstring)."""

    labels: tuple[str, ...]
    lids: list[str] | None
    attrs: dict[str, np.ndarray]
    discovery: np.ndarray
    words: dict[str, list[str]]
    state: np.ndarray
    tier: np.ndarray
    seq: np.ndarray
    start: np.ndarray
    end: np.ndarray
    strand: np.ndarray
    k: np.ndarray
    flags: np.ndarray
    eid: np.ndarray
    eids: list[str]
    seqids: dict[str, list[str]]
    lengths: dict[str, list[int]]
    indexed: dict[str, bool]  # lengths from the FASTA index (True) or from the loci's own coordinates (False)

    @property
    def n(self) -> int:
        return len(self.state)

    def lid(self, i: int) -> str:
        return lid_of(i) if self.lids is None else self.lids[i]


def lid_of(i: int) -> str:
    """The lid genotype gives the locus in row i (0-based)."""
    return f"L{i + 1:07d}"


def natural_key(name: str) -> tuple:
    """Sort key that puts chr2 before chr10."""
    return tuple(int(p) if p.isdigit() else p for p in _DIGITS.split(name))


def header_labels(path: Path) -> tuple[str, ...]:
    """The genome labels of loci.tsv's header, in column order, after checking its columns."""
    with open(path, encoding="utf-8", newline="") as fh:
        header = fh.readline().rstrip("\r\n").split("\t")
    labels = tuple(c[:-len("_state")] for c in header[len(ATTRS):] if c.endswith("_state"))
    want = [*ATTRS, *(f"{g}_{c}" for g in labels for c in PER_GENOME)]
    if not labels or header != want:
        raise UsageError(f"{path} is not a loci.tsv of synltr genotype: its header is not lid, family, ... flags, "
                         "then eid, state, tier, seqid, start, end, strand, k, flags per genome")
    return labels


def _count_rows(path: Path) -> int:
    """Data rows: lines after the header, the last one with or without its line end."""
    n, last = 0, b"\n"
    with open(path, "rb") as fh:
        while block := fh.read(1 << 24):
            n += block.count(b"\n")
            last = block[-1:]
    return max(n - 1 + (last != b"\n"), 0)


def read_loci(path: Path, fais: dict[str, dict[str, int] | None]) -> Loci:
    """Read loci.tsv at `path`. fais: label -> its FASTA index (sequence -> length), or None to take the sequences
    and their lengths from the loci's coordinates (the furthest end on each). A seqid missing from a genome's index
    is a UsageError: the index belongs to another assembly."""
    path = Path(path)
    labels = header_labels(path)
    G, n = len(labels), _count_rows(path)
    width = len(ATTRS) + G * len(PER_GENOME)
    reader = _Reader(path, labels, n, fais)
    with open(path, encoding="utf-8", newline="") as fh:
        fh.readline()
        i = 0
        while lines := list(islice(fh, _BLOCK)):
            rows = [ln.rstrip("\r\n").split("\t") for ln in lines]
            for j, r in enumerate(rows):
                if len(r) != width:
                    raise UsageError(f"{path}: line {i + j + 2} has {len(r)} columns; the header has {width}")
            if i + len(rows) > n:
                raise UsageError(f"{path} changed while it was read")
            reader.block(i, list(zip(*rows)))
            i += len(rows)
    if i != n:
        raise UsageError(f"{path} changed while it was read")
    return reader.finish()


class _Reader:
    """The arrays being filled, block by block."""

    def __init__(self, path: Path, labels: tuple[str, ...], n: int, fais: dict[str, dict[str, int] | None]):
        G = len(labels)
        self.path, self.labels = path, labels
        self.books: dict[str, dict[str, int]] = {w: {".": 0} for w in WORDS}
        self.attrs = {c: np.zeros(n, dtype=np.uint32) for c in (*WORDS, "length", "ltr_len")}
        self.discovery = np.zeros((n, (G + 7) // 8), dtype=np.uint8)
        self.state = np.zeros((n, G), dtype=np.uint8)
        self.tier = np.zeros((n, G), dtype=np.uint8)
        self.seq = np.full((n, G), -1, dtype=np.int32)
        self.start = np.zeros((n, G), dtype=np.uint32)
        self.end = np.zeros((n, G), dtype=np.uint32)
        self.strand = np.zeros((n, G), dtype=np.uint8)
        self.k = np.full((n, G), np.nan, dtype=np.float32)
        self.flags = np.zeros((n, G), dtype=np.uint32)
        self.eid = np.zeros((n, G), dtype=np.uint32)
        self.eids: list[str] = []
        self.lids: list[str] | None = None
        self.fais = {g: fais.get(g) for g in labels}
        self.seqbook = {g: {s: j for j, s in enumerate(fai)} if fai is not None else {} for g, fai in self.fais.items()}
        self.ends = {g: {} for g in labels}  # label -> seq code -> furthest end (genomes without an index)
        self.bits = {g: (j // 8, 1 << (j % 8)) for j, g in enumerate(labels)}
        self.disc_memo: dict[str, np.ndarray] = {}

    def _fail(self, row: int, what: str) -> UsageError:
        return UsageError(f"{self.path}: line {row + 2}: {what}")

    def _codes(self, values: tuple[str, ...], book: dict[str, int]) -> np.ndarray:
        return np.fromiter((book.setdefault(v, len(book)) for v in values), dtype=np.uint32, count=len(values))

    def _fixed(self, values: tuple[str, ...], book: dict[str, int], i: int, what: str) -> np.ndarray:
        try:
            return np.fromiter((book[v] for v in values), dtype=np.uint8, count=len(values))
        except KeyError as exc:
            j = values.index(exc.args[0])
            raise self._fail(i + j, f"unknown {what} {exc.args[0]!r}") from None

    def _ints(self, values: tuple[str, ...], i: int, what: str) -> np.ndarray:
        arr = np.asarray(values)
        arr = np.where(arr == ".", "0", arr)
        try:
            out = arr.astype(np.int64)
        except ValueError:
            j = next(j for j, v in enumerate(values) if v != "." and not v.isdigit())
            raise self._fail(i + j, f"{what} {values[j]!r} is not a whole number") from None
        if out.size and (out.min() < 0 or out.max() > MAX_COORD):
            j = int(np.argmax((out < 0) | (out > MAX_COORD)))
            raise self._fail(i + j, f"{what} {values[j]} is outside 0..{MAX_COORD}")
        return out

    def block(self, i: int, cols: list[tuple[str, ...]]) -> None:
        sl = slice(i, i + len(cols[0]))
        self._lids(i, cols[0])
        for c in ("family", "superfamily", "clade", "tsd"):
            self.attrs[c][sl] = self._codes(cols[ATTRS.index(c)], self.books[c])
        self.attrs["flags"][sl] = self._codes(cols[8], self.books["flags"])
        for c in ("length", "ltr_len"):
            self.attrs[c][sl] = self._ints(cols[ATTRS.index(c)], i, c)
        self.discovery[sl] = np.stack([self._discovery(v, i + j) for j, v in enumerate(cols[7])])
        for g, label in enumerate(self.labels):
            b = len(ATTRS) + g * len(PER_GENOME)
            self._genome(g, label, i, sl, cols[b:b + len(PER_GENOME)])

    def _lids(self, i: int, lids: tuple[str, ...]) -> None:
        if self.lids is None and any(lid != lid_of(i + j) for j, lid in enumerate(lids)):
            self.lids = [lid_of(j) for j in range(i)]
        if self.lids is not None:
            self.lids.extend(lids)

    def _discovery(self, field: str, row: int) -> np.ndarray:
        bits = self.disc_memo.get(field)
        if bits is None:
            bits = np.zeros(self.discovery.shape[1], dtype=np.uint8)
            for name in field.split(",") if field != "." else ():
                if name not in self.bits:
                    raise self._fail(row, f"discovery names {name!r}, which is not a genome of the file")
                byte, bit = self.bits[name]
                bits[byte] |= bit
            self.disc_memo[field] = bits
        return bits

    def _genome(self, g: int, label: str, i: int, sl: slice, cols: list[tuple[str, ...]]) -> None:
        eid, state, tier, seqid, start, end, strand, k, flags = cols
        self.state[sl, g] = self._fixed(state, _STATE, i, "state")
        self.tier[sl, g] = self._fixed(tier, _TIER, i, "tier")
        self.strand[sl, g] = self._fixed(strand, _STRAND, i, "strand")
        self.flags[sl, g] = self._codes(flags, self.books["flags"])
        kk = np.asarray(k)
        try:
            self.k[sl, g] = np.where(kk == ".", "nan", kk).astype(np.float32)
        except ValueError:
            j = next(j for j, v in enumerate(k) if v != "." and not _is_float(v))
            raise self._fail(i + j, f"{label}'s k {k[j]!r} is not a number") from None
        s, e = self._ints(start, i, f"{label}'s start"), self._ints(end, i, f"{label}'s end")
        has = np.asarray(seqid) != "."
        bad = has & ~((s >= 1) & (s <= e))
        if bad.any():
            j = int(np.argmax(bad))
            raise self._fail(i + j, f"{label}'s site {seqid[j]}:{start[j]}-{end[j]} is not 1 <= start <= end")
        self.start[sl, g], self.end[sl, g] = s, e
        self.seq[sl, g] = self._seqs(label, seqid, e, i)
        for j in np.flatnonzero(np.asarray(eid) != "."):
            name = eid[j]
            if name == f"{label}|{seqid[j]}:{start[j]}-{end[j]}":
                self.eid[i + j, g] = 1
            else:
                self.eid[i + j, g] = 2 + len(self.eids)
                self.eids.append(name)

    def _seqs(self, label: str, seqid: tuple[str, ...], end: np.ndarray, i: int) -> np.ndarray:
        book, fai = self.seqbook[label], self.fais[label]
        out = np.full(len(seqid), -1, dtype=np.int32)
        for j, name in enumerate(seqid):
            if name == ".":
                continue
            code = book.get(name)
            if code is None:
                if fai is not None:
                    raise self._fail(i + j, f"{label}'s seqid {name!r} is not in its FASTA index: the run's samples "
                                            "sheet names another assembly")
                code = book[name] = len(book)
            out[j] = code
        if fai is None:
            ends = self.ends[label]
            for code, e in zip(out.tolist(), end.tolist()):
                if code >= 0 and e > ends.get(code, 0):
                    ends[code] = e
        return out

    def finish(self) -> Loci:
        seqids, lengths, indexed = {}, {}, {}
        for g, label in enumerate(self.labels):
            fai = self.fais[label]
            if fai is not None:
                seqids[label], lengths[label], indexed[label] = list(fai), list(fai.values()), True
                continue
            names = sorted(self.seqbook[label], key=natural_key)
            old = self.seqbook[label]
            remap = np.zeros(len(names) + 1, dtype=np.int32)  # old code + 1 -> new code (+1), -1 stays -1
            remap[0] = -1
            for new, name in enumerate(names):
                remap[old[name] + 1] = new
            self.seq[:, g] = remap[self.seq[:, g] + 1]
            seqids[label] = names
            lengths[label] = [self.ends[label][old[s]] for s in names]
            indexed[label] = False
        words = {w: list(book) for w, book in self.books.items()}
        return Loci(labels=self.labels, lids=self.lids, attrs=self.attrs, discovery=self.discovery, words=words,
                    state=self.state, tier=self.tier, seq=self.seq, start=self.start, end=self.end,
                    strand=self.strand, k=self.k, flags=self.flags, eid=self.eid, eids=self.eids, seqids=seqids,
                    lengths=lengths, indexed=indexed)


def _is_float(v: str) -> bool:
    try:
        float(v)
    except ValueError:
        return False
    return True


def read_names(path: Path, loci: Loci) -> tuple[np.ndarray, list[str], int]:
    """A name per locus from a table of lid and name (tab-separated): with a header line naming the columns lid and
    name, or two columns and no header. Returns each locus's code in the names (0: none, "." included), the names
    ("." first), and how many rows name no locus of the run. A row without a name column is a UsageError."""
    path = Path(path)
    index = None if loci.lids is None else {lid: i for i, lid in enumerate(loci.lids)}
    codes = np.zeros(loci.n, dtype=np.uint32)
    book = {".": 0}
    lid_col, name_col, unknown = 0, 1, 0
    with open(path, encoding="utf-8", newline="") as fh:
        for n, line in enumerate(fh, 1):
            f = line.rstrip("\r\n").split("\t")
            if not line.strip() or line.startswith("#"):
                continue
            if n == 1 and "lid" in f:
                if "name" not in f:
                    raise UsageError(f"{path}: its header names no column 'name'")
                lid_col, name_col = f.index("lid"), f.index("name")
                continue
            if len(f) <= max(lid_col, name_col):
                raise UsageError(f"{path}: line {n} has no name column")
            lid = f[lid_col]
            if index is not None:
                i = index.get(lid, -1)
            else:
                m = re.fullmatch(r"L(\d+)", lid)
                i = int(m.group(1)) - 1 if m and lid == lid_of(int(m.group(1)) - 1) else -1
            if not 0 <= i < loci.n:
                unknown += 1
                continue
            codes[i] = book.setdefault(f[name_col], len(book))
    return codes, list(book), unknown
