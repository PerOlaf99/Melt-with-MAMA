"""rsID coordinates, the CLI ref-allele check, and ΔTm/Δarea on the clamped
fragment.

* ``dbsnp.resolve`` must return the 1-based position every caller expects
  (SPDI ``position`` is 0-based).  Checked against a trimmed copy of the
  real dbSNP JSON for rs113488022 (BRAF V600E, hg38 chr7:140753336 A>T).
* ``cli.analyze`` must reject a ref allele that does not match the genome
  (as ``design.design_variant`` and ``mama`` already did).
* ΔTm / Δarea of a pair are computed on the amplicon + 42-nt GC clamp --
  the fragment CTCE runs and the GUI plots -- by one helper,
  ``report.clamped_pair_melt``, shared by the pasted-pair pipeline, the
  design engine and the GUI chart.
"""
import json
import math
import os
import sys

import pytest

sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

from varmelt import cli, dbsnp, design  # noqa: E402
from varmelt import genome as g  # noqa: E402
from varmelt import report as rep  # noqa: E402
from varmelt import reference as refmod  # noqa: E402
from varmelt.gui.examples import BRAF_FLAT_VS_SLOPED  # noqa: E402

FIXTURE = os.path.join(os.path.dirname(__file__), "data",
                       "rs113488022_refsnp.json")
V600E_POS = 140753336            # hg38, 1-based (HGVS g.140753336A>T)
V600E_POS_HG19 = 140453136       # hg19, 1-based
CHR7_LEN = 159345973

_COMP = str.maketrans("ACGT", "TGCA")


def _rc(s):
    return s.translate(_COMP)[::-1]


@pytest.fixture
def refsnp(monkeypatch):
    """dbsnp.fetch_refsnp served from the real (trimmed) rs113488022 JSON."""
    with open(FIXTURE) as fh:
        data = json.load(fh)
    monkeypatch.setattr(dbsnp, "fetch_refsnp", lambda rsid, timeout=20: data)
    with dbsnp._RSID_LOCK:
        dbsnp._RSID_CACHE.clear()
    yield data
    with dbsnp._RSID_LOCK:
        dbsnp._RSID_CACHE.clear()


def _core():
    """A BRAF-like plus-strand stretch with the V600E 'A' at a known index
    (the reverse complement of the minus-strand example fragment, whose
    V600E base is the T at offset 80)."""
    filler = ("AGTCGATCGTACGATCGATCGATCGATCAGCTGACTCAGTCAGATCGTACGTAGCAT"
              "GCTAGCTAGCTAGCTAGCATCGTACGTAGCTAGCTACGATCGTACGTCGATCGATGCA")
    minus = filler[:100] + BRAF_FLAT_VS_SLOPED + filler[:100]
    assert minus[180] == "T"
    core = _rc(minus)
    a_idx = len(core) - 1 - 180
    assert core[a_idx] == "A"
    return core, a_idx


@pytest.fixture
def chr7(monkeypatch):
    """Stub UCSC: chr7 whose 1-based base V600E_POS is the V600E 'A' and
    whose preceding base (what the old 0-based position pointed at) is
    not."""
    core, a_idx = _core()
    core_start = (V600E_POS - 1) - a_idx           # 0-based genomic start
    pad = "CAGT" * 2000

    def fetch(assembly, chrom, start, end, local_2bit=None):
        out = []
        for p in range(start, end):
            k = p - core_start
            out.append(core[k] if 0 <= k < len(core)
                       else pad[p % len(pad)])
        return "".join(out)

    monkeypatch.setattr(g, "fetch_chrom_sizes",
                        lambda assembly, local_2bit=None: {"chr7": CHR7_LEN})
    monkeypatch.setattr(g, "fetch_sequence", fetch)
    monkeypatch.setattr(dbsnp, "rs_in", lambda *a, **k: {})
    assert fetch("hg38", "chr7", V600E_POS - 1, V600E_POS) == "A"
    assert fetch("hg38", "chr7", V600E_POS - 2, V600E_POS - 1) != "A"
    return fetch


# --------------------------------------------------------------- 1. rsID pos

def test_resolve_returns_1based_position(refsnp):
    spdi = refsnp["primary_snapshot_data"]["placements_with_allele"][0]
    assert spdi["alleles"][3]["allele"]["spdi"]["position"] == V600E_POS - 1
    assert dbsnp.resolve("rs113488022", "hg38") == ("chr7", V600E_POS,
                                                    "A", "T")
    # hg19 is a non-primary placement: the position is what matters here
    # (the alt chosen there is the first variant allele, not V600E's T)
    chrom, pos, ref, _ = dbsnp.resolve("rs113488022", "hg19")
    assert (chrom, pos, ref) == ("chr7", V600E_POS_HG19, "A")
    # the dbSNP HGVS name of the chosen allele carries the same number
    hgvs = spdi["alleles"][3]["hgvs"]
    assert hgvs == f"NC_000007.14:g.{V600E_POS}A>T"
    assert dbsnp.homologue("rs113488022", "hg38")["pos"] == V600E_POS


def test_design_variant_by_rsid_passes_ref_check(refsnp, chr7):
    r = design.design_variant(rsid="rs113488022", genome="hg38",
                              with_dbsnp=False, max_frag=240)
    assert (r.chrom, r.pos, r.ref, r.alt) == ("chr7", V600E_POS, "A", "T")
    assert r.candidates, "the V600E window yields primer pairs"
    for c in r.candidates:
        d = [k for k, (a, m) in enumerate(zip(c.wt_amp, c.mut_amp))
             if a != m]
        assert len(d) == 1 and c.wt_amp[d[0]] == "A" \
            and c.mut_amp[d[0]] == "T", "the V600E base itself is mutated"


# -------------------------------------------------------- 2. CLI ref check

def test_cli_analyze_rejects_wrong_ref(chr7, tmp_path):
    with pytest.raises(ValueError, match="does not match the reference"):
        cli.analyze(None, "chr7", V600E_POS, "C", "T", "hg38", 500,
                    str(tmp_path))
    # the neighbouring base (the old off-by-one position) is not V600E
    with pytest.raises(ValueError, match="does not match the reference"):
        cli.analyze(None, "chr7", V600E_POS - 1, "A", "T", "hg38", 500,
                    str(tmp_path))


def test_cli_analyze_accepts_matching_ref(chr7, tmp_path):
    r = cli.analyze(None, "chr7", V600E_POS, "a", "T", "hg38", 500,
                    str(tmp_path))
    i = r["idx"]
    assert r["refseq"][i] == "A" and r["altseq"][i] == "T"
    assert r["pairs"], "pairs designed around the variant"


def test_cli_pos_help_is_1based(capsys):
    with pytest.raises(SystemExit):
        cli.main(["--help"])
    out = " ".join(capsys.readouterr().out.split())
    assert "1-based" in out and "0-based position" not in out


# ------------------------------------------- 3. ΔTm / Δarea on the fragment

def _band_area(fd):
    """Δarea exactly as the GUI's shaded delta band pairs the bases
    (gui/plot.py _draw_delta_band): amplicon bases only, aligned at the
    mutation mark."""
    ref, alt = fd["ref_prof"], fd["alt_prof"]
    cl, side = fd["clamp_len"], fd["clamp_side"]

    def win(n):
        if side == "5'":
            return cl, n
        if side == "3'":
            return 0, n - cl
        return 0, n
    r_lo, r_hi = win(len(ref))
    a_lo, a_hi = win(len(alt))
    var = fd["mark_idx"] or 0
    total = 0.0
    for i, rt in enumerate(ref):
        j = i if i < var else i - fd["indel"]
        if r_lo <= i < r_hi and a_lo <= j < a_hi \
                and not math.isnan(rt) and not math.isnan(alt[j]):
            total += abs(alt[j] - rt)
    return total


def _v600e_pair():
    from varmelt.gui.examples import braf_v600e_items
    it = braf_v600e_items()[0]
    return it.wt, it.mut


@pytest.mark.parametrize("side", ["5'", "3'"])
def test_pair_numbers_match_plotted_clamped_curves(side):
    from varmelt.gui.model import Item
    wt, mut = _v600e_pair()
    del_mut = mut[:60] + mut[63:]                   # a 3-bp deletion too
    for m in (mut, del_mut):
        item = Item(kind="pair", name="x", wt=wt, mut=m, clamp=side)
        item.compute(0.013)
        r = item.result
        fd = item.fragment_profiles(0.013)
        assert fd["clamp_len"] == 42 and fd["clamp_side"] == side
        assert len(fd["ref_prof"]) == len(wt) + 42
        assert r["delta_area"] == round(_band_area(fd), 1), \
            "reported Δarea is the area between the plotted curves"
        # ΔTm is the mean shift over the amplicon bases of those curves
        amp = rep.amplicon_part(fd["ref_prof"], side, 42)
        amq = rep.amplicon_part(fd["alt_prof"], side, 42)
        assert r["ref_prof"] == amp and r["alt_prof"] == amq
        assert abs(r["delta"] - (sum(amq) / len(amq)
                                 - sum(amp) / len(amp))) < 1e-9


def test_clamp_none_is_the_bare_amplicon():
    wt, mut = _v600e_pair()
    r = cli.analyze_sequence_pair(wt, mut, clamp="none")
    assert r["ref_prof"] == refmod.calc_tm_profile(wt, Na=0.013)
    assert r["delta_area"] == round(rep.aligned_delta_area(
        r["ref_prof"], r["alt_prof"], r["idx"], 0), 1)


def test_fragment_profiles_reuse_the_pair_melt(monkeypatch):
    """The chart reuses the melt that produced the numbers (no second
    calculation that could drift from them)."""
    from varmelt.gui.model import Item
    wt, mut = _v600e_pair()
    item = Item(kind="pair", name="x", wt=wt, mut=mut, clamp="5'")
    item.compute(0.013)
    calls = []
    real = refmod.calc_tm_profile
    monkeypatch.setattr(refmod, "calc_tm_profile",
                        lambda *a, **k: calls.append(1) or real(*a, **k))
    fd = item.fragment_profiles(0.013)
    assert calls == [] and fd["alt_prof"] is not None
    item.fragment_profiles(0.0517)                  # other Na: recomputed
    assert len(calls) == 2


def test_design_delta_area_matches_the_added_pair():
    """The Design dialog's Δarea is the number the main window shows after
    "Add" (it was computed on a 500-bp window melt before)."""
    filler = ("AGTCGATCGTACGATCGATCGATCGATCAGCTGACTCAGTCAGATCGTACGTAGCAT"
              "GCTAGCTAGCTAGCTAGCATCGTACGTAGCTAGCTACGATCGTACGTCGATCGATGCA"
              "AGTCGATCGTACGATCGATCGATCGATCAGCTGACTCAGTCAGATCGTACGTAGCAT"
              )[:144]
    refseq = filler + BRAF_FLAT_VS_SLOPED + filler[:8]
    r = design.design_variant(chrom="chr7", pos=180, ref="T", alt="A",
                              refseq_override=refseq, with_dbsnp=False,
                              max_frag=240, na=0.013)
    assert r.candidates
    for c in r.candidates[:3]:
        p = cli.analyze_sequence_pair(c.wt_amp, c.mut_amp,
                                      clamp=c.clamp or "none")
        assert c.delta_area == p["delta_area"], (c.delta_area,
                                                 p["delta_area"])


def test_3prime_clamp_is_attached_as_pcr_makes_it():
    """The clamp is a 5' tail of the reverse primer: the oligo is clamp +
    primer, and the fragment's top strand ends with the clamp's reverse
    complement (as hetmelt has it)."""
    from varmelt import primers as pr, report, hetmelt
    rc = pr.GC_CLAMP.translate(str.maketrans("ACGT", "TGCA"))[::-1]
    assert pr.clamp_on_top("3'") == rc and pr.clamp_on_top("5'") == pr.GC_CLAMP
    fp, rp = pr.attach_clamp("AAAA", "CCCC", "3'")
    assert fp == "AAAA" and rp == pr.GC_CLAMP + "CCCC"
    frag, n = report.clamp_fragment("ACGTACGT", "3'")
    assert frag == "ACGTACGT" + rc and n == len(pr.GC_CLAMP)
    assert hetmelt.attach_clamp("ACGTACGT", pr.GC_CLAMP, "3'")[0] == frag
