"""Three-allele simulated CE: hetmelt.predict_three, cesim with three
fractions, and the window opened from the main window."""
import math
import os
import sys

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pytest

from varmelt import cesim, hetmelt
from varmelt import primers as pr
from varmelt.gui.examples import braf_ctce_2005_items

NAMES = ("wt", "V600E", "D594G")


@pytest.fixture(scope="module")
def braf():
    v600e, d594g = braf_ctce_2005_items()
    return v600e.wt, v600e.mut, d594g.mut


@pytest.fixture(scope="module")
def pred3(braf):
    return hetmelt.predict_three(*braf, clamp_seq=pr.GC_CLAMP,
                                 clamp_side="3'", names=NAMES)


def test_nine_species(pred3):
    sp = pred3["species"]
    assert len(sp) == 9 and pred3["n_alleles"] == 3
    assert [s["name"] for s in sp if s["kind"] == "homoduplex"] == \
        ["Homo1", "Homo2", "Homo3"]
    assert sorted(s["alleles"] for s in sp) == sorted(
        (i, j) for i in range(3) for j in range(3))
    dts = [s["dtm"] for s in sp]
    assert dts == sorted(dts, reverse=True)          # most stable first
    wt = [s for s in sp if s["alleles"] == (0, 0)][0]
    assert wt["dtm"] == 0.0
    # the mut1/mut2 heteroduplexes carry both mismatches and elute last
    assert {s["alleles"] for s in sp[-2:]} == {(1, 2), (2, 1)}
    assert all("+" in s["label"] for s in sp[-2:])


def test_agrees_with_the_pair_prediction(braf, pred3):
    """wt/mut1 species have the Tm the two-allele prediction gives."""
    wt, _, d594g = braf
    pair = hetmelt.predict_pair(wt, d594g, clamp_seq=pr.GC_CLAMP,
                                clamp_side="3'")
    by_label = {s["label"]: s["tm_site"] for s in pair["species"]}
    three = {s["label"]: s["tm_site"] for s in pred3["species"]
             if 0 in s["alleles"] and 1 not in s["alleles"]}
    for lab in ("G\u00b7T", "A\u00b7C"):
        assert math.isclose(three[lab], by_label[lab], abs_tol=1e-6)


def test_triallelic_snv_and_refusals():
    amp = "ACGT" * 20
    g = amp[:40] + "G" + amp[41:]
    c = amp[:40] + "C" + amp[41:]
    p = hetmelt.predict_three(amp, g, c, clamp_side="5'")
    assert len(p["species"]) == 9
    assert all(s["site"] == 41 for s in p["species"])
    assert sum(1 for s in p["species"] if s["kind"] == "homoduplex") == 3
    nxt = amp[:41] + "A" + amp[42:]                  # neighbouring base
    with pytest.raises(ValueError):
        hetmelt.predict_three(amp, g, nxt)
    with pytest.raises(ValueError):
        hetmelt.predict_three(amp, g, g)
    with pytest.raises(ValueError):
        hetmelt.predict_three(amp, g, amp[:40] + amp[41:])   # deletion


def test_mass_action_over_three(pred3):
    assert cesim.mass_action3((2, 1, 1)) == [0.5, 0.25, 0.25]
    sim = cesim.simulate(pred3, fractions=(0.9, 0.05, 0.05))
    assert math.isclose(sum(p["height"] for p in sim["peaks"]), 40.0)
    by_pair = {p["pair"]: p["fraction"] for p in sim["peaks"]}
    assert math.isclose(by_pair["wt / wt"], 0.81)
    assert math.isclose(by_pair["V600E / V600E"], 0.0025)
    assert math.isclose(by_pair["wt / V600E"], 0.045)
    assert math.isclose(by_pair["V600E / D594G"], 0.0025)
    assert len(by_pair) == 9
    # a third each by default; the typical layout is for four peaks
    even = cesim.simulate(pred3)
    assert all(math.isclose(p["fraction"], 1 / 9) for p in even["peaks"])
    with pytest.raises(ValueError):
        cesim.simulate(pred3, spacing="typical")
    assert cesim.simulate(pred3, spacing="melting")["unit"] == "rel"


def test_window_from_main_window(monkeypatch):
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication, QInputDialog
    from varmelt.gui.main import MainWindow
    app = QApplication.instance() or QApplication([])
    win = MainWindow()
    for it in braf_ctce_2005_items():
        win.project.add(it)
        it.compute(win.project.na)
    win._refresh_list()
    win.list.setCurrentRow(0)                        # V600E
    asked = []

    def pick(*a, **k):
        asked.append(a[3])
        return a[3][0], True
    monkeypatch.setattr(QInputDialog, "getItem", pick)
    win._open_simulated_ce3()
    assert asked and "D594G" in asked[0][0]
    dlg = win._cesim_dialogs[-1]
    app.processEvents()
    assert dlg.three and dlg.table.rowCount() == 9
    assert dlg.names == ["wt", "V600E", "D594G"]
    assert dlg.spacing_combo.findData("typical") == -1
    dlg._set_three(5.0, 5.0)
    assert [round(x, 3) for x in dlg.fractions()] == [0.9, 0.05, 0.05]
    assert "90.0 %" in dlg.wt_label.text()
    # one variant pushed up: the other gives way to stay within 100 %
    dlg.frac3[0][1].setValue(98.0)
    assert math.isclose(dlg.frac3[1][1].value(), 2.0)
    text = dlg.table_text()
    assert "Alleles (top / bottom)" in text and "wt / V600E" in text
    assert not dlg.chart.grab().isNull()
    dlg.close()
    # a typed second variant
    monkeypatch.setattr(QInputDialog, "getItem",
                        lambda *a, **k: (a[3][-1], True))
    wt = win.project.items[0].result["refseq"]
    pos = 10
    base = "A" if wt[pos - 1] != "A" else "C"
    monkeypatch.setattr(QInputDialog, "getText",
                        lambda *a, **k: (f"{pos} {base}", True))
    win._open_simulated_ce3()
    dlg = win._cesim_dialogs[-1]
    assert dlg.names[2] == f"{pos}{wt[pos - 1]}>{base}"
    dlg.close()
    win.close()


def test_window_follows_the_pair_drawn_in_the_chart(monkeypatch):
    """The window simulates the pair drawn in the melt chart, not just the
    highlighted list row (V600E highlighted, only D594G drawn -> D594G)."""
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication, QInputDialog
    from varmelt.gui.main import MainWindow
    app = QApplication.instance() or QApplication([])
    win = MainWindow()
    for it in braf_ctce_2005_items():
        win.project.add(it)
        it.compute(win.project.na)
    v600e, d594g = win.project.items
    v600e.plot = False
    win._refresh_list()
    win.list.setCurrentRow(0)                        # V600E highlighted
    win._open_simulated_ce()
    dlg = win._cesim_dialogs[-1]
    labels = {dlg.table.item(r, 2).text() for r in range(4)}
    assert labels == {"G/G", "A/A", "G\u00b7T", "A\u00b7C"}   # D594G
    dlg.close()
    # both drawn: the highlighted one
    v600e.plot = True
    win._open_simulated_ce()
    dlg = win._cesim_dialogs[-1]
    assert {dlg.table.item(r, 2).text() for r in range(4)} == \
        {"T/T", "A/A", "T\u00b7T", "A\u00b7A"}
    dlg.close()
    # several drawn, highlighted one not among them: asked
    extra = braf_ctce_2005_items()[0]
    extra.name = "single"
    extra.kind = "seq"
    win.project.items.insert(0, extra)
    win._refresh_list()
    win.list.setCurrentRow(0)
    asked = []
    monkeypatch.setattr(QInputDialog, "getItem",
                        lambda *a, **k: (asked.append(a[3]) or a[3][1], True))
    win._open_simulated_ce()
    assert asked and len(asked[0]) == 2
    dlg = win._cesim_dialogs[-1]
    assert "G\u00b7T" in dlg.table_text()
    dlg.close()
    win.close()
