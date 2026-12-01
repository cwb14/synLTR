import gzip

import pytest

from synltr.base.log import UsageError
from synltr.view.tracks import read_track, track_kind

SEQS = ["chr1", "chr2"]


def test_bed_is_shifted_to_one_based_and_sorted(tmp_path):
    p = tmp_path / "x.bed"
    p.write_text("# c\nbrowser x\nchr2\t9\t20\tb\t0\t-\nchr1\t0\t5\ta\nchr1\t7\t7\tpoint\t0\t+\nchrM\t0\t1\n")
    t = read_track(p, SEQS)
    assert t.kind == "features" and t.dropped == 1
    assert list(zip(t.seq.tolist(), t.start.tolist(), t.end.tolist(), t.names, t.strand.tolist())) == [
        (0, 1, 5, "a", 0), (0, 8, 8, "point", 1), (1, 10, 20, "b", 2)]


def test_gff3_keeps_top_level_features(tmp_path):
    p = tmp_path / "x.gff3.gz"
    with gzip.open(p, "wt") as fh:
        fh.write("##gff-version 3\nchr1\ts\tgene\t10\t90\t.\t-\t.\tID=g1\n"
                 "chr1\ts\texon\t10\t20\t.\t-\t.\tParent=g1\nchr1\ts\tLTR_retrotransposon\t5\t9\t.\t+\t.\tName=te%201\n")
    t = read_track(p, SEQS, name="genes")
    assert t.name == "genes" and t.names == ["te 1", "g1"] and t.types == ["LTR_retrotransposon", "gene"]


def test_gff3_fasta_section_ends_the_features(tmp_path):
    p = tmp_path / "x.gff3"
    p.write_text("chr1\ts\tgene\t10\t90\t.\t-\t.\tID=g1\n##FASTA\n>chr1\nACGT\n")
    assert read_track(p, SEQS).names == ["g1"]


def test_bedgraph_values(tmp_path):
    p = tmp_path / "x.bg"
    p.write_text("chr1\t0\t10\t1.5\nchr1\t10\t20\t-2\n")
    t = read_track(p, SEQS)
    assert t.kind == "signal" and t.value.tolist() == [1.5, -2.0] and t.names == []


@pytest.mark.parametrize("name, text, message", [
    ("x.bed", "chr1\tx\t5\n", "line 1: invalid literal"),
    ("x.bed", "chr1\t1\n", "at least 3 columns"),
    ("x.gff3", "chr1\ts\tgene\t9\t5\t.\t+\t.\tID=a\n", "is empty or negative"),
    ("x.txt", "", "a track is .gff3"),
])
def test_bad_tracks_fail(tmp_path, name, text, message):
    p = tmp_path / name
    p.write_text(text)
    with pytest.raises(UsageError, match=message):
        read_track(p, SEQS)


def test_kinds():
    from pathlib import Path

    assert track_kind(Path("a.BedGraph.gz")) == ("bedgraph", "signal")
    assert track_kind(Path("a.gff")) == ("gff3", "features")
