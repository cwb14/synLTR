"""Synthetic runs for the viewer's tests."""
import random
from datetime import UTC, datetime
from pathlib import Path

from builders import genome_state as gs

from synltr.calls.loci import Locus
from synltr.calls.manifest import write_manifest
from synltr.calls.tables import write_loci_tsv
from synltr.io.samples import Sample

LABELS = ("A", "B", "C")
LENGTHS = {"chr1": 2_000_000, "chr2": 1_000_000, "chr10": 500_000}


def write_run(folder: Path, loci: list[Locus], labels=LABELS, fai: dict[str, dict[str, int]] | None = None,
              groups: dict[str, str] | None = None) -> Path:
    """A run folder: loci.tsv of `loci`, and with `fai` a manifest.json whose genomes' FASTAs have these indexes
    (label -> sequence -> length; the FASTAs themselves are empty)."""
    folder.mkdir(parents=True, exist_ok=True)
    samples = []
    for g in labels:
        fasta = folder / "fasta" / f"{g}.fa"
        if fai is not None and g in fai:
            fasta.parent.mkdir(exist_ok=True)
            fasta.write_text("")
            Path(f"{fasta}.fai").write_text("".join(f"{s}\t{n}\t0\t60\t61\n" for s, n in fai[g].items()))
        samples.append(Sample(g, fasta, f"/x/{g}", (groups or {}).get(g), None))
    write_loci_tsv(loci, samples, folder / "loci.tsv")
    if fai is not None:
        now = datetime.now(UTC).replace(microsecond=0)
        write_manifest(folder / "manifest.json", ["synltr", "genotype"], {}, samples, {}, now, now)
    return folder


def random_loci(n: int, seed: int = 1, labels=LABELS, lengths=LENGTHS) -> list[Locus]:
    """n loci, each annotated in one genome and called at random in the others (sites near the member's)."""
    rng = random.Random(seed)
    seqs = list(lengths)
    out = []
    for j in range(n):
        disc = rng.choice(labels)
        seq = rng.choice(seqs)
        length = rng.randrange(300, 12000)
        start = rng.randrange(1, lengths[seq] - length - 2000)
        states = {}
        for g in labels:
            if g == disc:
                states[g] = gs("P", "annot", seq, start, start + length - 1, rng.choice("+-"),
                               round(rng.random() * 0.1, 6))
                continue
            st = rng.choice("PPPSTEEEEDOGU")
            off = rng.randrange(0, 1000)
            if st in "PST":
                states[g] = gs(st, rng.choice(["high", "medium", "low"]), seq, start + off, start + off + length - 1,
                               rng.choice("+-"), flags=rng.choice([[], [], ["inv"]]))
            elif st in "EDO":
                states[g] = gs(st, rng.choice(["high", "medium"]), seq, start + off, start + off + 4, "+",
                               flags=rng.choice([[], ["tsd_match"]]))
            else:
                states[g] = gs(st, "." if st == "U" else "high", flags=["no_call"] if st == "U" else [])
        out.append(Locus(lid=f"L{j + 1:07d}", members={disc: f"{disc}|{seq}:{start}-{start + length - 1}"},
                         discovery=[disc], family=f"fam{rng.randrange(25)}", superfamily=rng.choice(["Gypsy", "Copia",
                                                                                                    None]),
                         clade=rng.choice(["Tekay", "Ale", None]), length=length, ltr_len=rng.randrange(100, 1500),
                         tsd="ACGTA", states=states))
    return out

