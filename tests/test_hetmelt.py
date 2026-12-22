"""Predicted CTCE peaks (varmelt.hetmelt / python -m varmelt.peaks).

All offline: the amplicons are stored in tests/data.
"""
import json
import os
import subprocess
import sys

import pytest

from varmelt import hetmelt as H
from varmelt import peaks

DATA = os.path.join(os.path.dirname(__file__), "data")
ROOT = os.path.join(os.path.dirname(__file__), "..")


def _load(name):
    with open(os.path.join(DATA, name)) as fh:
        return json.load(fh)


RS1695 = _load("rs1695_gstp1_amplicon.json")
KRAS = _load("kras_exon1_amplicon.json")


def _names_labels(pred):
    return [(s["name"], s["label"]) for s in pred["species"]]


def test_default_clamp_is_meltscope_clamp():
    from varmelt.primers import GC_CLAMP
    assert H.DEFAULT_CLAMP == GC_CLAMP and len(GC_CLAMP) == 42


def test_scan_refactor_keeps_reference_profile():
    """reference.calc_tm_profile now runs through _scan_profile; a
    heteroduplex with ddG 0 and identical strands is the homoduplex."""
    seq = H.DEFAULT_CLAMP + RS1695["amplicon"]
    homo = H._homo_profile(seq, 0.013)
    het0 = H._het_profile(seq, seq, 130, 0.0, 0.013)
    assert max(abs(a - b) for a, b in zip(homo, het0)) < 1e-9


def test_rs1695_order():
    p = H.predict_peaks(RS1695["amplicon"], RS1695["pos"], RS1695["alt"])
    assert RS1695["amplicon"][RS1695["pos"] - 1] == "A"
    assert _names_labels(p) == [("Homo1", "G/G"), ("Homo2", "A/A"),
                                ("Hetero1", "G\u00b7T"),
                                ("Hetero2", "A\u00b7C")]
    assert p["order"] == "G/G A/A G\u00b7T A\u00b7C"
    assert [s["allele"] for s in p["species"]] == ["G", "A", None, None]
    assert [s["mismatch"] for s in p["species"][2:]] == ["GT", "AC"]
    tms = [s["tm_site"] for s in p["species"]]
    assert tms == sorted(tms, reverse=True)
    # REPORT.md section 4 / 7.5: dom Tm 74.82 / 74.10 / 73.10 / 72.87
    doms = [s["tm_domain"] for s in p["species"]]
    for got, want in zip(doms, (74.82, 74.10, 73.10, 72.87)):
        assert abs(got - want) < 0.05
    assert p["pattern_model"][0] == 0.0 and p["pattern_model"][-1] == 1.0
    assert 0.2 < p["pattern_model"][1] < 0.5 < p["pattern_model"][2] < 1
    assert p["pattern_empirical"] == [0.0, 0.27, 0.82, 1.0]
    assert p["variant"] == {"pos": 88, "ref": "A", "alt": "G",
                            "type": "snv"}
    assert p["fragment"]["clamp_side"] == "5'"
    assert p["fragment"]["length"] == len(RS1695["amplicon"]) + 42
    assert p["flags"]["lowest_domain"] is True
    assert p["warnings"] == []


def test_rs1695_other_strand_same_physics():
    """The same fragment written from the reverse primer (clamp then on the
    3' side) gives the same Tm values with complementary labels."""
    amp = RS1695["amplicon"]
    rc = H._rc(amp)
    pos = len(amp) - RS1695["pos"] + 1
    p = H.predict_peaks(rc, pos, "C", clamp_side="3'")
    f = H.predict_peaks(amp, RS1695["pos"], "G")
    assert p["order"] == "C/C T/T T\u00b7G C\u00b7A"
    for a, b in zip(p["species"], f["species"]):
        assert abs(a["tm_site"] - b["tm_site"]) < 1e-6


@pytest.mark.parametrize("alt,order", [
    # REPORT.md section 3: the strand-labelled KRAS standard shows the first
    # heteroduplex is G·A for TGT, G·G for CGT and G·T for AGT
    ("T", "G/G T/T G\u00b7A T\u00b7C"),
    ("C", "C/C G/G G\u00b7G C\u00b7C"),
    ("A", "G/G A/A G\u00b7T A\u00b7C"),
])
def test_kras_codon12(alt, order):
    p = H.predict_peaks(KRAS["amplicon"], KRAS["codon12_first"], alt,
                        clamp_seq=KRAS["clamp40"], clamp_side="3'")
    assert p["order"] == order
    if alt == "C":     # G>C: homoduplexes co-migrate (GCC in the paper)
        assert p["flags"]["homoduplex_tie"]


def test_indel_homoduplex_only():
    p = H.predict_peaks(RS1695["amplicon"], RS1695["pos"], "-")
    assert [s["kind"] for s in p["species"]] == ["homoduplex"] * 2
    assert {s["label"] for s in p["species"]} == {"wt/wt", "mut/mut"}
    assert p["variant"]["type"] == "indel" and p["variant"]["alt"] == "-"
    assert p["flags"]["indel"] and p["pattern_empirical"] is None
    assert any("heteroduplex" in w for w in p["warnings"])
    ins = H.predict_pair(RS1695["amplicon"],
                         RS1695["amplicon"][:50] + "TT"
                         + RS1695["amplicon"][50:])
    assert ins["variant"]["type"] == "indel" and len(ins["species"]) == 2


def test_at_snv_placeholder_warning():
    amp = RS1695["amplicon"]
    i = next(k for k in range(60, 120) if amp[k] == "A")
    p = H.predict_peaks(amp, i + 1, "T")
    assert p["flags"]["placeholder_ddg"]
    assert {s["mismatch"] for s in p["species"][2:]} == {"AA", "TT"}
    assert any("placeholder" in w for w in p["warnings"])


def test_bad_input():
    with pytest.raises(ValueError):
        H.predict_peaks(RS1695["amplicon"], 0, "G")
    with pytest.raises(ValueError):
        H.predict_peaks(RS1695["amplicon"], RS1695["pos"], "A")
    with pytest.raises(ValueError):
        H.predict_peaks("ACGNNT" * 10, 3, "A")
    with pytest.raises(ValueError):
        H.norm_clamp_side("middle")


def test_deterministic_and_not_aliased():
    a = H.predict_peaks(RS1695["amplicon"], RS1695["pos"], "G")
    a["species"][0]["label"] = "mutated by caller"
    b = H.predict_peaks(RS1695["amplicon"], RS1695["pos"], "G")
    H._predict_cached.cache_clear()
    H._het_profile.cache_clear()
    H._homo_profile.cache_clear()
    c = H.predict_peaks(RS1695["amplicon"], RS1695["pos"], "G")
    assert b == c and b["species"][0]["label"] == "G/G"
    assert json.dumps(b, sort_keys=True) == json.dumps(c, sort_keys=True)


def _cli(*args):
    return subprocess.run([sys.executable, "-m", "varmelt.peaks", *args],
                          cwd=ROOT, capture_output=True, text=True,
                          timeout=120)


def test_cli_json_roundtrip():
    r = _cli("--amplicon", RS1695["amplicon"], "--pos",
             str(RS1695["pos"]), "--alt", "G", "--json")
    assert r.returncode == 0, r.stderr
    got = json.loads(r.stdout)
    want = H.predict_peaks(RS1695["amplicon"], RS1695["pos"], "G")
    want["source"] = None
    assert got == json.loads(json.dumps(want))
    for key in ("species", "order", "pattern_model", "pattern_empirical",
                "variant", "fragment", "flags", "warnings", "na",
                "measure", "model", "model_version", "source"):
        assert key in got
    for s in got["species"]:
        assert set(s) == {"name", "kind", "label", "allele", "top",
                          "bottom", "mismatch", "ddg", "tm_site",
                          "tm_domain"}
    mut = (RS1695["amplicon"][:RS1695["pos"] - 1] + "G"
           + RS1695["amplicon"][RS1695["pos"]:])
    r2 = _cli("--wt", RS1695["amplicon"], "--mut", mut, "--json")
    assert r2.returncode == 0 and json.loads(r2.stdout) == got
    r3 = _cli("--wt", RS1695["amplicon"], "--mut", mut)
    assert r3.returncode == 0 and "Hetero1  G\u00b7T" in r3.stdout


def test_cli_errors():
    r = _cli("--amplicon", "ACGT" * 20, "--pos", "500", "--alt", "G")
    assert r.returncode == 1 and "outside the amplicon" in r.stderr
    r = _cli("--json")
    assert r.returncode == 1 and "exactly one" in r.stderr
    r = _cli("--rsid", "rs1695")
    assert r.returncode == 1 and "--fwd" in r.stderr


@pytest.mark.parametrize("strand", ["+", "-"])
def test_rsid_route_offline(monkeypatch, strand):
    """--rsid builds the amplicon between the primers (stubbed genome),
    on either genomic strand."""
    from varmelt import dbsnp, genome
    amp = RS1695["amplicon"]
    left, right = "AT" * 300 + "C", "G" + "TA" * 300
    plus = left + amp + right
    gpos0 = 10000                                    # window start
    vpos = gpos0 + len(left) + RS1695["pos"]         # 1-based genomic
    ref, alt = "A", "G"
    if strand == "-":
        plus = H._rc(plus)
        vpos = gpos0 + len(plus) - (len(left) + RS1695["pos"]) + 1
        ref, alt = "T", "C"
    monkeypatch.setattr(dbsnp, "homologue", lambda rs, assembly: {
        "rsid": rs, "chrom": "chr11", "pos": vpos, "ref": ref, "alt": alt})
    monkeypatch.setattr(genome, "chrom_start_end",
                        lambda a, c, w, centre=None, local_2bit=None:
                        ("chr11", gpos0, gpos0 + len(plus), 10 ** 8))
    monkeypatch.setattr(genome, "fetch_sequence",
                        lambda a, c, s, e, local_2bit=None:
                        plus[s - gpos0:e - gpos0])
    args = peaks.build_parser().parse_args(
        ["--rsid", "rs1695", "--fwd", RS1695["fwd"], "--rev",
         RS1695["rev"], "--genome", "hg38"])
    out = peaks.run(args)
    assert out["order"] == "G/G A/A G\u00b7T A\u00b7C"
    assert out["variant"] == {"pos": 88, "ref": "A", "alt": "G",
                              "type": "snv"}
    assert out["source"]["strand"] == strand
    assert out["source"]["amplicon"] == amp
    span = out["source"]["amplicon_end"] - out["source"]["amplicon_start"]
    assert span == len(amp) - 1


# ------------------------------------------------- santalucia-nn mismatch set
def test_default_params_unchanged_and_reported():
    p = H.predict_peaks(RS1695["amplicon"], RS1695["pos"], "G")
    assert p["mismatch_params"] == "kras-fit" == H.DEFAULT_MISMATCH_PARAMS
    assert [s["ddg"] for s in p["species"][2:]] == [3.21, 3.75]
    with pytest.raises(ValueError):
        H.predict_peaks(RS1695["amplicon"], RS1695["pos"], "G",
                        mismatch_params="nonsense")


def test_nn_tables_complete():
    """16 Watson-Crick stacks and every single-mismatch stack (4 WC
    neighbours x 12 ordered mismatches x 2 sides)."""
    assert len(H.NN_WC) == 16 and len(H.NN_MM) == 96
    assert H.NN_WC["AA/TT"] == (-7.9, -22.2)       # SantaLucia & Hicks 2004
    assert H.NN_MM["CG/GT"] == (-4.1, -11.7)       # Allawi & SantaLucia 1997


def test_nn_stack_terms_by_hand():
    """G>A in ...CGA... : G.T heteroduplex (G top) = stacks CG/GT and GA/TT
    minus the mean of the G and A homoduplex Watson-Crick stacks."""
    x, y = "TTCGATT", "TTCAATT"
    t = H.nn_stack_terms(x, y, 3)
    mm1, mm2 = H.NN_MM["CG/GT"], H.NN_MM["GA/TT"]
    w = [H.NN_WC[k] for k in ("CG/GC", "CA/GT", "GA/CT", "AA/TT")]
    assert t[0][0] == pytest.approx(mm1[0] - (w[0][0] + w[1][0]) / 2)
    assert t[1][1] == pytest.approx(mm2[1] - (w[2][1] + w[3][1]) / 2)
    assert H.stack_ddg(t) > 0                       # a mismatch destabilises


def test_nn_rs1695_order_and_no_placeholder():
    p = H.predict_peaks(RS1695["amplicon"], RS1695["pos"], "G",
                        mismatch_params="santalucia-nn")
    assert p["order"] == "G/G A/A G\u00b7T A\u00b7C"
    assert p["mismatch_params"] == "santalucia-nn"
    assert 2.0 < p["species"][2]["ddg"] < p["species"][3]["ddg"] < 6.0
    amp = RS1695["amplicon"]
    i = next(k for k in range(60, 120) if amp[k] == "A")
    q = H.predict_peaks(amp, i + 1, "T", mismatch_params="santalucia-nn")
    assert not q["flags"]["placeholder_ddg"]
    assert not any("placeholder" in w for w in q["warnings"])


@pytest.mark.parametrize("alt", ["T", "C", "A"])
def test_nn_kras_codon12_gn_first(alt):
    """KRAS 2001-02 archive strand labels: the G.N heteroduplex is first."""
    p = H.predict_peaks(KRAS["amplicon"], KRAS["codon12_first"], alt,
                        clamp_seq=KRAS["clamp40"], clamp_side="3'",
                        mismatch_params="santalucia-nn")
    assert p["species"][2]["top"] == "G"


def test_heteroduplex_profiles_cached():
    amp = H.DEFAULT_CLAMP + RS1695["amplicon"]
    v = 42 + RS1695["pos"] - 1
    mut = amp[:v] + "G" + amp[v + 1:]
    H._het_pair_profiles.cache_clear()
    a = H.heteroduplex_profiles(amp, mut)
    assert [h["label"] for h in a] == ["A\u00b7C", "G\u00b7T"]
    assert all(len(h["profile"]) == len(amp) for h in a)
    pred = H.predict_peaks(RS1695["amplicon"], RS1695["pos"], "G")
    tms = {s["label"]: s["tm_site"] for s in pred["species"]}
    for h in a:
        assert h["profile"][v] == pytest.approx(tms[h["label"]], abs=1e-3)
    H.heteroduplex_profiles(amp, mut)
    assert H._het_pair_profiles.cache_info().hits == 1
    assert H.heteroduplex_profiles(amp, amp[:50] + amp[51:]) == []


def test_cli_mismatch_params():
    out = subprocess.run(
        [sys.executable, "-m", "varmelt.peaks", "--amplicon",
         RS1695["amplicon"], "--pos", str(RS1695["pos"]), "--alt", "G",
         "--mismatch-params", "santalucia-nn", "--json"],
        cwd=ROOT, capture_output=True, text=True, check=True)
    assert json.loads(out.stdout)["mismatch_params"] == "santalucia-nn"
    bad = subprocess.run(
        [sys.executable, "-m", "varmelt.peaks", "--amplicon",
         RS1695["amplicon"], "--pos", "88", "--alt", "G",
         "--mismatch-params", "x"], cwd=ROOT, capture_output=True, text=True)
    assert bad.returncode == 2


def test_tandem_substitution_warning_is_not_called_indel():
    from varmelt import hetmelt
    from varmelt.gui.examples import BRAF_FLAT_VS_SLOPED as wt
    i = wt.index("GTGAAATCTC") + 1                # V600D: TG>AT
    mut = wt[:i] + "AT" + wt[i + 2:]
    r = hetmelt.predict_pair(wt, mut, clamp_side="3'")
    w = " ".join(r["warnings"])
    assert "tandem mismatch" in w and "indel" not in w
    assert [s["kind"] for s in r["species"]] == ["homoduplex"] * 2


def test_braf_ctce_2005_example_pairs():
    from varmelt.gui.examples import braf_ctce_2005_items, BRAF_FLAT_VS_SLOPED
    v600e, d594g = braf_ctce_2005_items()
    for it in (v600e, d594g):
        assert it.kind == "pair" and it.clamp == "3'"
        d = [k for k, (a, b) in enumerate(zip(it.wt, it.mut)) if a != b]
        assert len(d) == 1
    assert v600e.mut[80] == "A" and BRAF_FLAT_VS_SLOPED[80] == "T"
    assert d594g.mut[62] == "G" and BRAF_FLAT_VS_SLOPED[61:64] == "GAT"
