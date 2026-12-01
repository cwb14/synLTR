"""synltr view end to end: every coordinate of loci.tsv comes back out of the data files."""
import csv
import json
import re

import numpy as np
import pytest
from view.viewtoy import LABELS, LENGTHS, write_run

from synltr.calls.states import ALLELES
from synltr.cli import main
from synltr.view.build import seq_groups
from synltr.view.pack import chunk_payload, unpack
from synltr.view.read import TIERS


def page_meta(html: str) -> dict:
    m = re.search(r'<script type="application/json" id="synltr-meta">(.*?)</script>', html, re.DOTALL)
    return json.loads(m.group(1))


def read_folder(out):
    """meta and every data file of a viewer folder, unpacked."""
    meta = page_meta((out / "index.html").read_text())
    chunks = {p.stem: unpack(chunk_payload(p.read_text())) for p in (out / "data").glob("*.js")}
    return meta, chunks


def rows_of(run):
    with open(run / "loci.tsv", newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def check_round_trip(run, meta, chunks):
    """Every genome's state, tier and coordinates of every locus, as loci.tsv holds them."""
    rows = rows_of(run)
    lcols, linfo = chunks["loci"]
    G = len(meta["genomes"])
    assert meta["n"] == len(rows) and lcols["st"].shape == (len(rows), G)
    found = {}
    for g, genome in enumerate(meta["genomes"]):
        for f in genome["chunks"]:
            cols, info = chunks[f["name"]]
            assert len(cols["locus"]) == f["rows"]
            for s in range(info["seq0"], info["seq1"]):
                a, b = info["offsets"][s - info["seq0"]], info["offsets"][s - info["seq0"] + 1]
                starts = cols["start"][a:b]
                assert np.all(np.diff(starts.astype(np.int64)) >= 0)  # sorted by start
                lens = cols["len"][a:b]
                assert (lens.max() if len(lens) else 0) == info["maxlen"][s - info["seq0"]]
                for r in range(a, b):
                    i = int(cols["locus"][r])
                    e = int(cols["eid"][r])
                    found[i, g] = (genome["seqids"][s], int(cols["start"][r]), int(cols["start"][r] + cols["len"][r] - 1),
                                   meta["strands"][cols["strand"][r]], float(cols["k"][r]),
                                   linfo["words"]["flags"][cols["flags"][r]], e, info["eids"][e - 2] if e >= 2 else None)
                    assert lcols["where"][i, g] == genome["chunks"].index(f) + 1
    n_coords = 0
    for i, row in enumerate(rows):
        assert row["lid"] == f"L{i + 1:07d}"
        assert linfo["words"]["family"][lcols["family"][i]] == row["family"]
        assert int(lcols["length"][i]) == int(row["length"])
        for g, label in enumerate(LABELS):
            st = lcols["st"][i, g]
            assert ALLELES[(st & 15) - 1] == row[f"{label}_state"] and TIERS[st >> 4] == row[f"{label}_tier"]
            if row[f"{label}_seqid"] == ".":
                assert (i, g) not in found and lcols["where"][i, g] == 0
                continue
            n_coords += 1
            seqid, start, end, strand, k, flags, e, other = found[i, g]
            assert (seqid, start, end, strand, flags) == (row[f"{label}_seqid"], int(row[f"{label}_start"]),
                                                          int(row[f"{label}_end"]), row[f"{label}_strand"],
                                                          row[f"{label}_flags"])
            assert (np.isnan(k) and row[f"{label}_k"] == ".") or abs(k - float(row[f"{label}_k"])) < 1e-6
            eid = row[f"{label}_eid"]
            assert (e == 0) == (eid == ".")
            if e == 1:
                assert eid == f"{label}|{seqid}:{start}-{end}"
            elif e >= 2:
                assert other == eid
    assert n_coords == len(found)


def test_every_coordinate_round_trips(big_run, tmp_path):
    out = tmp_path / "view"
    assert main(["view", str(big_run), "-o", str(out)]) == 0
    meta, chunks = read_folder(out)
    assert [g["label"] for g in meta["genomes"]] == list(LABELS)
    assert meta["genomes"][0]["seqids"] == list(LENGTHS) and meta["genomes"][0]["indexed"]
    assert meta["genomes"][0]["lengths"] == list(LENGTHS.values())
    check_round_trip(big_run, meta, chunks)


def test_small_files_split_by_sequence(big_run, tmp_path, monkeypatch):
    """With a small target every sequence gets its own data file, and the round trip still holds."""
    from synltr.view import build

    monkeypatch.setattr(build, "CHUNK_ROWS", 10)
    out = tmp_path / "view"
    assert main(["view", str(big_run), "-o", str(out)]) == 0
    meta, chunks = read_folder(out)
    assert [(f["seq0"], f["seq1"]) for f in meta["genomes"][0]["chunks"]] == [(0, 1), (1, 2), (2, 3)]
    check_round_trip(big_run, meta, chunks)


def test_member_names_and_runs_without_a_manifest(small_loci, tmp_path, caplog):
    run = write_run(tmp_path / "run", small_loci)
    out = tmp_path / "v"
    assert main(["view", str(run), "-o", str(out), "--title", "toy <run>"]) == 0
    meta, chunks = read_folder(out)
    check_round_trip(run, meta, chunks)
    assert not meta["genomes"][0]["indexed"] and meta["genomes"][0]["seqids"] == ["chr1", "chr2", "chr10"]
    html = (out / "index.html").read_text()
    assert "<title>toy &lt;run&gt; · synLTR view</title>" in html and meta["title"] == "toy <run>"
    assert "{{" not in html and "/*{{" not in html


def test_single_file_holds_every_data_file(big_run, tmp_path):
    out = tmp_path / "one.html"
    assert main(["view", str(big_run), "-o", str(out), "--single-file"]) == 0
    html = out.read_text()
    meta = page_meta(html)
    assert meta["inline"] is True
    names = re.findall(r'<script>synltrChunk\("([^"]+)"', html)
    assert sorted(names) == sorted(["loci"] + [f["name"] for g in meta["genomes"] for f in g["chunks"]])
    assert not (tmp_path / "data").exists()


def test_rerun_replaces_its_own_files_only(big_run, tmp_path, monkeypatch):
    from synltr.view import build

    out = tmp_path / "view"
    monkeypatch.setattr(build, "CHUNK_ROWS", 10)
    assert main(["view", str(big_run), "-o", str(out)]) == 0
    assert (out / "data" / "g0_c2.js").exists()
    (out / "data" / "notes.txt").write_text("mine")
    monkeypatch.setattr(build, "CHUNK_ROWS", 10**6)
    assert main(["view", str(big_run), "-o", str(out)]) == 0
    assert not (out / "data" / "g0_c2.js").exists() and (out / "data" / "notes.txt").read_text() == "mine"


def test_default_output_places(big_run):
    assert main(["view", str(big_run)]) == 0
    assert (big_run / "view" / "index.html").is_file()
    assert main(["view", str(big_run), "--single-file"]) == 0
    assert (big_run / "view.html").is_file()


@pytest.mark.parametrize("args, message", [
    (["--track", "Z=x.bed"], "'Z' is not a genome"),
    (["--track", "A"], "expected LABEL=FILE"),
    (["--track", "A=missing.bed"], "no such file"),
])
def test_usage_errors(big_run, args, message, capsys):
    assert main(["view", str(big_run), *args]) == 2
    assert message in capsys.readouterr().err


def test_no_loci_and_mismatched_manifest(tmp_path, small_loci, capsys):
    assert main(["view", str(tmp_path)]) == 2
    assert "holds no loci.tsv" in capsys.readouterr().err
    run = write_run(tmp_path / "run", small_loci, fai={g: LENGTHS for g in LABELS})
    other = write_run(tmp_path / "other", small_loci, labels=("A", "B", "C"), fai={g: LENGTHS for g in LABELS})
    text = (other / "manifest.json").read_text().replace('"label": "C"', '"label": "D"')
    (run / "manifest.json").write_text(text)
    assert main(["view", str(run)]) == 2
    assert "are not those of its manifest.json" in capsys.readouterr().err


def test_seq_groups():
    assert seq_groups(np.array([5, 1, 1, 1, 9, 0, 0]), target=4) == [(0, 1), (1, 4), (4, 5), (5, 7)]
    assert seq_groups(np.array([0, 0, 0]), target=4) == [(0, 3)]
    assert seq_groups(np.array([], dtype=int), target=4) == []


def test_tracks_are_packed(big_run, tmp_path):
    gff = tmp_path / "genes.gff3"
    gff.write_text("##gff-version 3\nchr1\tx\tgene\t100\t900\t.\t+\t.\tID=g1;Name=Zm%3B1\n"
                   "chr1\tx\tmRNA\t100\t900\t.\t+\t.\tID=t1;Parent=g1\nchrZ\tx\tgene\t1\t9\t.\t-\t.\tID=g9\n"
                   "chr2\tx\tgene\t50\t60\t.\t-\t.\tID=g2\n")
    bg = tmp_path / "s.bedGraph"
    bg.write_text("track type=bedGraph\nchr10\t0\t100\t0.5\nchr10\t100\t200\t2\n")
    out = tmp_path / "view"
    assert main(["view", str(big_run), "-o", str(out), "--track", f"A={gff}", "--track", f"B={bg}"]) == 0
    meta, chunks = read_folder(out)
    t0, t1 = meta["tracks"]
    assert (t0["name"], t0["genome"], t0["kind"], t0["rows"]) == ("genes.gff3", 0, "features", 2)
    assert (t1["genome"], t1["kind"], t1["rows"]) == (1, "signal", 2)
    cols, info = chunks[t0["chunks"][0]["name"]]
    assert cols["start"].tolist() == [100, 50] and (cols["start"] + cols["len"] - 1).tolist() == [900, 60]
    assert [info["names"][j] for j in cols["name"]] == ["Zm;1", "g2"] and cols["strand"].tolist() == [1, 2]
    assert info["offsets"] == [0, 1, 2, 2]
    cols, info = chunks[t1["chunks"][0]["name"]]
    assert cols["start"].tolist() == [1, 101] and cols["value"].tolist() == [0.5, 2.0] and info["seq0"] == 0


def test_names_are_packed(small_loci, tmp_path, capsys):
    run = write_run(tmp_path / "run", small_loci)
    names = tmp_path / "names.tsv"
    names.write_text("L0000003\tCinful\nL0000042\tnone\n")
    out = tmp_path / "v"
    assert main(["view", str(run), "-o", str(out), "--names", str(names)]) == 0
    meta, chunks = read_folder(out)
    cols, info = chunks["loci"]
    assert meta["names"] == "names.tsv" and [info["words"]["name"][c] for c in cols["name"]] == \
        [".", ".", "Cinful", ".", "."]
    names.write_text("L0000042\tnone\n")
    assert main(["view", str(run), "-o", str(out), "--names", str(names)]) == 2
    assert "no lid in it is a locus" in capsys.readouterr().err
    assert main(["view", str(run), "-o", str(out), "--names", str(tmp_path / "gone.tsv")]) == 2


def test_a_genome_without_positions(small_loci, tmp_path):
    """No index and no locus with a position in C: no sequences, no data files, and the page still builds."""
    from builders import genome_state as gs

    for loc in small_loci:
        loc.states["C"] = gs("U", ".")
        loc.members.pop("C", None)
    run = write_run(tmp_path / "run", small_loci)
    out = tmp_path / "v"
    assert main(["view", str(run), "-o", str(out)]) == 0
    meta, chunks = read_folder(out)
    c = meta["genomes"][2]
    assert (c["seqids"], c["lengths"], c["chunks"], c["rows"]) == ([], [], [], 0)
    check_round_trip(run, meta, chunks)
