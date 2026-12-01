import math

import numpy as np
import pytest
from view.viewtoy import write_run

from synltr.base.log import UsageError
from synltr.calls.states import ALLELES
from synltr.view.read import TIERS, header_labels, lid_of, natural_key, read_loci, read_names


def test_reads_every_field(tmp_path, small_loci):
    run = write_run(tmp_path / "run", small_loci)
    loci = read_loci(run / "loci.tsv", {g: None for g in "ABC"})
    assert loci.labels == ("A", "B", "C") and loci.n == 5 and loci.lids is None
    # no index: the sequences the loci name, in natural order, as long as their furthest end
    assert loci.seqids == {"A": ["chr1", "chr2", "chr10"], "B": ["chr1", "chr2"], "C": ["chr1"]}
    assert loci.lengths["A"] == [5100, 8, 400] and loci.lengths["B"] == [2600, 5010]
    assert not any(loci.indexed.values())
    letter = lambda i, g: ALLELES[loci.state[i, g] - 1]
    assert [letter(0, g) for g in range(3)] == ["P", "E", "D"]
    assert TIERS[loci.tier[0, 0]] == "annot" and TIERS[loci.tier[2, 2]] == "."
    assert loci.seq[0, 2] == -1 and loci.start[0, 2] == 0  # D without a site
    assert loci.seq[2, 0] == 1 and (loci.start[2, 0], loci.end[2, 0]) == (7, 8)  # a D with its junction
    assert math.isclose(loci.k[0, 0], 0.02, rel_tol=1e-6) and np.isnan(loci.k[0, 1])
    assert loci.strand[1, 1] == 2  # "-"
    words = loci.words
    assert words["flags"][loci.flags[1, 0]] == "tsd_match" and words["flags"][loci.attrs["flags"][2]] == "multi_member"
    assert words["family"][loci.attrs["family"][1]] == "A;B,C" and loci.attrs["family"][2] == 0
    assert words["tsd"][loci.attrs["tsd"][4]] == "." and loci.attrs["superfamily"][3] == 0
    # member names: the usual one is a code, any other is kept
    assert loci.eid[0, 0] == 1 and loci.eid[1, 2] == 1 and loci.eid[0, 1] == 0
    assert loci.eid[1, 1] == 2 and loci.eids == ["B:e2"]
    # discovery bitsets
    assert loci.discovery[1, 0] == 0b110 and loci.discovery[0, 0] == 0b001


def test_seqids_follow_the_index_and_a_foreign_seqid_fails(tmp_path, small_loci):
    fai = {g: {"chr10": 600, "chr2": 6000, "chr1": 5000, "chrUn": 9} for g in "ABC"}
    run = write_run(tmp_path / "run", small_loci, fai=fai)
    loci = read_loci(run / "loci.tsv", fai)
    assert loci.seqids["A"] == ["chr10", "chr2", "chr1", "chrUn"] and loci.lengths["A"] == [600, 6000, 5000, 9]
    assert loci.seq[3, 0] == 0 and all(loci.indexed.values())
    with pytest.raises(UsageError, match=r"line 2: A's seqid 'chr1' is not in its FASTA index"):
        read_loci(run / "loci.tsv", {**fai, "A": {"chrX": 10}})


def test_lids_kept_when_not_in_row_order(tmp_path, small_loci):
    small_loci[3].lid = "L0000009"
    run = write_run(tmp_path / "run", small_loci)
    loci = read_loci(run / "loci.tsv", {})
    assert loci.lids == ["L0000001", "L0000002", "L0000003", "L0000009", "L0000005"]
    assert loci.lid(3) == "L0000009" and lid_of(0) == "L0000001"


@pytest.mark.parametrize("edit, message", [
    (lambda f: f[:10] + ["Q"] + f[11:], r"line 2: unknown state 'Q'"),
    (lambda f: f[:13] + ["x1"] + f[14:], r"line 2: A's start 'x1' is not a whole number"),
    (lambda f: f[:13] + ["6000"] + f[14:], r"line 2: A's site chr1:6000-5100 is not 1 <= start <= end"),
    (lambda f: f[:16] + ["zz"] + f[17:], r"line 2: A's k 'zz' is not a number"),
    (lambda f: f[:7] + ["A,Z"] + f[8:], r"line 2: discovery names 'Z'"),
    (lambda f: f[:5], r"line 2 has 5 columns"),
])
def test_broken_rows_fail_with_the_line(tmp_path, small_loci, edit, message):
    run = write_run(tmp_path / "run", small_loci)
    lines = (run / "loci.tsv").read_text().splitlines()
    lines[1] = "\t".join(edit(lines[1].split("\t")))
    (run / "loci.tsv").write_text("\n".join(lines) + "\n")
    with pytest.raises(UsageError, match=message):
        read_loci(run / "loci.tsv", {})


def test_header_must_be_a_genotype_loci_table(tmp_path):
    p = tmp_path / "loci.tsv"
    p.write_text("lid\tfamily\n")
    with pytest.raises(UsageError, match="not a loci.tsv of synltr genotype"):
        header_labels(p)


def test_natural_order():
    assert sorted(["chr10", "chr2", "chr1", "scaf_100", "scaf_9"], key=natural_key) == \
        ["chr1", "chr2", "chr10", "scaf_9", "scaf_100"]


def test_blocks_join_seamlessly(tmp_path, monkeypatch):
    """Rows read in blocks give the same arrays as one block."""
    from view.viewtoy import random_loci

    from synltr.view import read
    run = write_run(tmp_path / "run", random_loci(50))
    whole = read_loci(run / "loci.tsv", {})
    monkeypatch.setattr(read, "_BLOCK", 7)
    parts = read_loci(run / "loci.tsv", {})
    for name in ("state", "tier", "seq", "start", "end", "strand", "eid", "discovery"):
        np.testing.assert_array_equal(getattr(whole, name), getattr(parts, name))
    np.testing.assert_array_equal(whole.k, parts.k)
    # dictionary codes follow the order words are first met, which blocks change; the words do not
    def words(r, codes):
        return [r.words["flags"][c] for c in codes.ravel()]

    assert words(whole, whole.flags) == words(parts, parts.flags)
    assert words(whole, whole.attrs["flags"]) == words(parts, parts.attrs["flags"])
    assert whole.seqids == parts.seqids and whole.lengths == parts.lengths


def test_names_with_and_without_a_header(tmp_path, small_loci):
    run = write_run(tmp_path / "run", small_loci)
    loci = read_loci(run / "loci.tsv", {})
    p = tmp_path / "n.tsv"
    p.write_text("x\tname\tlid\n1\tRLG_cinful\tL0000002\n2\tRLC_ji\tL0000004\n3\tRLC_ji\tL0009999\n")
    codes, words, unknown = read_names(p, loci)
    assert [words[c] for c in codes] == [".", "RLG_cinful", ".", "RLC_ji", "."] and unknown == 1
    p.write_text("# a comment\nL0000001\tA b\n\nL0000005\tc\n")
    codes, words, unknown = read_names(p, loci)
    assert [words[c] for c in codes] == ["A b", ".", ".", ".", "c"] and unknown == 0
    p.write_text("lid\tfamily\n")
    with pytest.raises(UsageError, match="names no column 'name'"):
        read_names(p, loci)
    p.write_text("L0000001\n")
    with pytest.raises(UsageError, match="line 1 has no name column"):
        read_names(p, loci)


def test_last_row_without_a_line_end(tmp_path, small_loci):
    run = write_run(tmp_path / "run", small_loci)
    p = run / "loci.tsv"
    p.write_text(p.read_text().rstrip("\n"))
    assert read_loci(p, {}).n == 5
