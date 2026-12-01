import pytest
from builders import genome_state as gs
from builders import make_locus
from view.viewtoy import LABELS, LENGTHS, random_loci, write_run


@pytest.fixture
def small_loci():
    """Five loci of A, B and C: member names that are and are not '<label>|<seqid>:<start>-<end>', a family with
    separators, none, flags, every coordinate-less state."""
    return [
        make_locus("L0000001", gs("P", "annot", "chr1", 101, 5100, "+", 0.02), gs("E", "high", "chr1", 50, 54, "+"),
                   gs("D", "low"), members={"A": "A|chr1:101-5100"}),
        make_locus("L0000002", gs("E", "high", "chr1", 200, 204, "+", flags=["tsd_match"]),
                   gs("S", "medium", "chr2", 10, 5010, "-"), gs("P", "annot", "chr1", 1, 50, "+", 0.04),
                   members={"B": "B:e2", "C": "C|chr1:1-50"}, discovery=["B", "C"], family="A;B,C"),
        make_locus("L0000003", gs("D", "low", "chr2", 7, 8), gs("P", "annot", "chr2", 5, 400, "+", 0.01),
                   gs("U", ".", flags=["no_call"]), members={"B": "B|chr2:5-400"}, discovery=["B"], family=None,
                   flags=["multi_member"]),
        make_locus("L0000004", gs("P", "annot", "chr10", 1, 400, "-", 0.03), gs("U", "."), gs("G", "high"),
                   members={"A": "A|chr10:1-400"}, superfamily=None, clade=None),
        make_locus("L0000005", gs("T", "high", "chr1", 3000, 3999, "+"), gs("O", "medium", "chr1", 2500, 2600, "+"),
                   gs("P", "annot", "chr1", 900, 1999, "+", 0.0), members={"C": "C|chr1:900-1999"},
                   discovery=["C"], tsd=None),
    ]



@pytest.fixture
def big_run(tmp_path):
    """A run of 3000 random loci with FASTA indexes, in tmp_path/run."""
    return write_run(tmp_path / "run", random_loci(3000), fai={g: LENGTHS for g in LABELS})
