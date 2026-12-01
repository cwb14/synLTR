"""The page's core.js under Node: it reads the data files back to loci.tsv, and its filters, pixel bins and
drawings agree with the same rules computed here. Skipped without Node 18 or later (it needs DecompressionStream)."""
import csv
import json
import math
import os
import re
import shutil
import subprocess
import xml.etree.ElementTree as ET
from pathlib import Path

import pytest
from view.viewtoy import LABELS, LENGTHS

from synltr.cli import main

HERE = Path(__file__).resolve().parent
CORE = HERE.parents[1] / "src" / "synltr" / "view" / "assets" / "core.js"


def _node():
    exe = os.environ.get("NODE") or shutil.which("node")
    if not exe:
        return None
    try:
        out = subprocess.run([exe, "--version"], capture_output=True, text=True, timeout=30, check=False).stdout
    except OSError:
        return None
    m = re.match(r"v(\d+)", out.strip())
    return exe if m and int(m.group(1)) >= 18 else None


NODE = _node()
pytestmark = pytest.mark.skipif(NODE is None, reason="Node 18 or later (set NODE= to its path) not found")


@pytest.fixture(scope="module")
def checked(tmp_path_factory):
    from view.viewtoy import random_loci, write_run

    tmp = tmp_path_factory.mktemp("corejs")
    run = write_run(tmp / "run", random_loci(3000), fai={g: LENGTHS for g in LABELS})
    out = tmp / "view"
    names = tmp / "names.tsv"  # every 7th locus "alpha", every 11th (not 7th) "fam1x"
    names.write_text("lid\tname\n" + "".join(f"L{i + 1:07d}\t{'alpha' if i % 7 == 0 else 'fam1x'}\n"
                                            for i in range(3000) if i % 7 == 0 or i % 11 == 0))
    assert main(["view", str(run), "-o", str(out), "--names", str(names)]) == 0
    res = subprocess.run([NODE, str(HERE / "core_check.cjs"), str(CORE), str(out)], capture_output=True, text=True,
                         timeout=600, check=False)
    assert res.returncode == 0, res.stderr
    with open(run / "loci.tsv", newline="") as fh:
        rows = list(csv.DictReader(fh, delimiter="\t"))
    return json.loads(res.stdout), rows


def classes(rows, shown=LABELS, min_tier=0):
    """Per locus (present, absent) counts over `shown`: P S T present, E absent, a call below min_tier missing
    (tier codes . low medium high annot = 0..4)."""
    tiers = {".": 0, "low": 1, "medium": 2, "high": 3, "annot": 4}
    out = []
    for row in rows:
        p = a = 0
        for g in shown:
            st, tier = row[f"{g}_state"], tiers[row[f"{g}_tier"]]
            if tier < min_tier:
                continue
            p += st in "PST"
            a += st == "E"
        out.append((p, a))
    return out


def test_every_call_reads_back(checked):
    js, rows = checked
    assert js["n"] == len(rows)
    for row, got in zip(rows, js["calls"]):
        assert got[0] == row["lid"]
        for g, (state, tier, c) in zip(LABELS, got[1:]):
            assert (state, tier) == (row[f"{g}_state"], row[f"{g}_tier"])
            if row[f"{g}_seqid"] == ".":
                assert c is None
                continue
            seqid, start, end, strand, k, flags, eid = c
            assert (seqid, start, end, strand, flags) == (row[f"{g}_seqid"], int(row[f"{g}_start"]),
                                                          int(row[f"{g}_end"]), row[f"{g}_strand"], row[f"{g}_flags"])
            assert (k is None) == (row[f"{g}_k"] == ".")
            if k is not None:
                assert math.isclose(k, float(row[f"{g}_k"]), rel_tol=1e-6)
            assert eid == (None if row[f"{g}_eid"] == "." else row[f"{g}_eid"])


def test_counts_and_filters(checked):
    js, rows = checked
    pa = classes(rows)
    assert js["carriers"] == [p for p, _ in pa] and js["resolved"] == [p + a for p, a in pa]
    cls = [0 if p + a < 2 else 4 if p == 0 else 1 if a == 0 else 3 if p == 1 else 2 for p, a in pa]
    assert js["cls"] == cls
    expect = {
        "family": [int("fam1" in r["family"] or (i % 7 != 0 and i % 11 == 0)) for i, r in enumerate(rows)],
        "byname": [int(r["family"] == "alpha" or i % 7 == 0) for i, r in enumerate(rows)],
        "regex": [int(r["family"] == "fam1") for r in rows],
        "polymorphic": [int(p > 0 and a > 0) for p, a in pa],
        "backbone_absent": [int(r["A_state"] == "E") for r in rows],
        "carriers2": [int(p == 2) for p, _ in pa],
        "length": [int(1000 <= int(r["length"]) <= 5000) for r in rows],
        "high_only": [int(p > 0 and a > 0) for p, a in classes(rows, min_tier=3)],
        "two_genomes": [int(p > 0 and a > 0) for p, a in classes(rows, shown=("A", "B"))],
    }
    for name, want in expect.items():
        assert js["passes"][name] == want, name
        assert 0 < sum(want) < len(rows), name  # each case filters something and keeps something


def test_view_and_bins(checked):
    js, rows = checked
    W, length = 1000, LENGTHS["chr1"]
    on = [(i, r) for i, r in enumerate(rows) if r["A_seqid"] == "chr1"]
    col = js["collect"]
    assert sorted(col["i"]) == [i for i, _ in on] and col["count"] == len(on)
    bpp = length / W
    where = {i: (int(r["A_start"]), int(r["A_end"])) for i, r in on}
    for i, x0, x1 in zip(col["i"], col["x0"], col["x1"]):
        assert math.isclose(x0, (where[i][0] - 1) / bpp) and math.isclose(x1, where[i][1] / bpp)
    assert js["allCount"] == sum(r["A_seqid"] != "." for r in rows)
    # bins: each locus counts in every bin it covers, per row by its class there
    pa = classes(rows)
    for key, bp, shown in (("bins", 1, LABELS), ("bins4", 4, LABELS), ("binsCA", 4, ("C", "A"))):
        nb = -(-W // bp)
        counts = [0] * (len(shown) * nb * 5)
        summary = [0] * (nb * 5)
        for i, x0, x1 in zip(col["i"], col["x0"], col["x1"]):
            q0, q1 = math.floor(x0), math.floor(max(x0, x1 - 1e-6))
            b0, b1 = max(0, q0) // bp, min(W - 1, q1) // bp
            p, a = pa[i]
            kind = 0 if p + a < 2 else 4 if p == 0 else 1 if a == 0 else 3 if p == 1 else 2
            cb = {"P": 1, "S": 1, "T": 1, "E": 2}.get(rows[i]["A_state"], 3)
            for x in range(b0, b1 + 1):
                summary[x * 5 + kind] += 1
                for k, g in enumerate(shown):
                    c = {"P": 1, "S": 1, "T": 1, "E": 2}.get(rows[i][f"{g}_state"], 3)
                    o = (x * len(shown) + k) * 5
                    counts[o + c - 1] += 1
                    if c != 3 and cb != 3:
                        counts[o + 4] += 1
                        counts[o + 3] += c != cb
        assert js[key]["summary"] == summary and js[key]["counts"] == counts, key
    assert (js["bins4"]["W"], js["bins4"]["binPx"]) == (250, 4)
    assert js["binWidth"] == [12, 4, 1, 12, 4]


def test_drawings_are_svg(checked):
    js, _ = checked
    assert js["svgs"]["macro"]["micro"] is False and js["svgs"]["all"]["micro"] is False
    assert js["svgs"]["micro"]["micro"] is True and 0 < js["svgs"]["micro"]["count"] < 300
    for name, d in js["svgs"].items():
        root = ET.fromstring(d["svg"])
        tags = {el.tag.split("}")[1] for el in root.iter()}
        assert {"rect", "path", "text"} <= tags, name
        texts = [el.text for el in root.iter() if el.tag.endswith("text")]
        assert "A" in texts and "loci" in texts, name
    assert "chr10" in [el.text for el in ET.fromstring(js["svgs"]["all"]["svg"]).iter()]


def test_review_fixes_and_opened_tracks(checked):
    js, _ = checked
    assert js["regexG"] == [True, False, True, True, True]
    o = js["opened"]
    assert (o["rows"], o["dropped"], o["kind"]) == (2, 1, "features")
    assert o["start"] == [10, 50] and o["len"] == [81, 11] and o["strand"] == [1, 2] and o["names"] == ["a;b", "g2"]
    assert o["offsets"] == [0, 1, 2, 2] and o["rowsIn"] == [[0, 1], [1, 1]]  # chr1's gene ends at base 90
    s = js["openedSignal"]
    assert s == {"kind": "signal", "start": [1, 21], "len": [10, 1], "value": [1.5, -2], "offsets": [0, 0, 0, 2]}
    assert "line 1" in js["badTrack"] and js["formats"] == ["gff3", "bed", "bedgraph", None]
    assert js["emptySegments"] == []
    f = js["failing"]
    assert (f["calls"], f["redraws"], f["failed"], f["pending"]) == (1, 1, 1, 0)
    assert f["failures"] == ["g0_c0: gone"]


def test_names(checked):
    js, _ = checked
    assert js["names"] == ["alpha" if i % 7 == 0 else "fam1x" if i % 11 == 0 else None for i in range(3000)]


def test_queries_and_numbers(checked):
    js, _ = checked
    q = js["queries"]
    assert q["region"] == {"kind": "region", "g": 0, "seq": 0, "from": 1000, "to": 2000}
    assert q["point"] == {"kind": "region", "g": 0, "seq": 1, "from": 999, "to": 2000, "mark": 1500}
    assert q["seq"] == {"kind": "region", "g": 0, "seq": 0, "from": 0, "to": LENGTHS["chr1"]}
    assert q["lid"] == {"kind": "locus", "i": 2}
    assert q["all"] == {"kind": "region", "g": 0, "seq": -1, "from": 0, "to": sum(LENGTHS.values())}
    assert q["other"] == {"kind": "region", "g": 1, "seq": 2, "from": 0, "to": 100}
    assert q["genome"]["g"] == 2 and q["genome"]["seq"] == -1
    assert q["text"] == {"kind": "text", "text": "fam1"}
    assert q["bad"]["kind"] == "error" and q["missing"] == {"kind": "error", "message": "B has no sequence chrQ"}
    assert q["mb"] == {"kind": "region", "g": 0, "seq": 0, "from": 499999, "to": 1500000}
    assert js["ticks"] == ["1.5 Mb", "1.25 Mb", "12.5 kb", "950", "1.23 Mb", "2.5 kb", "40 bp", 100000, 5]
