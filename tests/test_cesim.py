"""Simulated CE (varmelt.cesim and the GUI window): mass action, peak order,
separation, detection limit, and the window opened from the main window."""
import math
import os
import sys

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
sys.path.insert(0, os.path.join(os.path.dirname(__file__), ".."))

import pytest

from varmelt import cesim, hetmelt

AMP = "ACGT" * 20
MUT = AMP[:40] + "G" + AMP[41:]          # A>G: heteroduplexes G·T and A·C


@pytest.fixture(scope="module")
def pred():
    return hetmelt.predict_pair(AMP, MUT, clamp_side="5'")


def _apex_near(sim, pos, half=0.01):
    return max(y for x, y in zip(sim["x"], sim["y"]) if abs(x - pos) <= half)


def test_mass_action():
    m = cesim.mass_action(0.5)
    assert m == {"wt_homo": 0.25, "mut_homo": 0.25, "het": 0.25}
    m = cesim.mass_action(0.05)
    assert math.isclose(m["wt_homo"], 0.9025)
    assert math.isclose(m["mut_homo"], 0.0025)
    assert math.isclose(m["het"], 0.0475)
    for f in (0.0, 0.013, 0.3, 0.77, 1.0):
        m = cesim.mass_action(f)
        assert math.isclose(m["wt_homo"] + m["mut_homo"] + 2 * m["het"], 1.0)
    assert cesim.mass_action(-1)["wt_homo"] == 1.0
    assert cesim.mass_action(2)["mut_homo"] == 1.0


def test_peaks_follow_prediction_and_layout(pred):
    # spacing from melting, linear in each peak's drop in Tm
    assert cesim.simulate(pred, 0.5)["spacing"] == "run"      # the default
    sim = cesim.simulate(pred, 0.5, spacing="melting")
    assert sim["unit"] == "rel"
    names = [p["name"] for p in sim["peaks"]]
    assert names == [s["name"] for s in pred["species"]]
    tms = [s["tm_site"] for s in pred["species"]]
    span = max(tms) - min(tms)
    assert math.isclose(sim["span_tm"], span)
    for pk, tm in zip(sim["peaks"], tms):
        assert math.isclose(pk["pos"], (tms[0] - tm) / span, abs_tol=1e-3)
    assert "drop in Tm" in sim["axis_note"]
    assert all(math.isclose(p["fraction"], 0.25) for p in sim["peaks"])
    assert sim["order"] == pred["order"]
    # the typical observed layout instead
    typ = cesim.simulate(pred, 0.5, spacing="typical")
    pos = {p["name"]: p["pos"] for p in typ["peaks"]}
    for name, want in zip(("Homo1", "Homo2", "Hetero1", "Hetero2"),
                          hetmelt.EMPIRICAL_PATTERN):
        assert math.isclose(pos[name], want)
    assert "typical" in typ["axis_note"]
    with pytest.raises(ValueError):
        cesim.simulate(pred, spacing="guess")


def test_wildtype_homoduplex_is_the_reference_allele(pred):
    sim = cesim.simulate(pred, 0.05)
    by_allele = {p["allele"]: p["fraction"] for p in sim["peaks"]
                 if p["kind"] == "homoduplex"}
    assert math.isclose(by_allele["A"], 0.9025)
    assert math.isclose(by_allele["G"], 0.0025)


def test_fixed_scale_heights_add_up_to_40(pred):
    for f in (0.5, 0.05, 0.3, 0.9, 0.0, 1.0):
        sim = cesim.simulate(pred, f)
        assert math.isclose(sum(p["height"] for p in sim["peaks"]), 40.0)
    sim = cesim.simulate(pred, 0.5)
    assert all(math.isclose(p["height"], 10.0) for p in sim["peaks"])
    # 95/5: the rare homoduplex is 0.05**2 of 40, each heteroduplex 1.9
    sim = cesim.simulate(pred, 0.05)
    h = sorted(round(p["height"], 4) for p in sim["peaks"])
    assert h == [0.1, 1.9, 1.9, 36.1]
    # the drawn trace reaches each peak's height at its position (on the
    # typical layout, where no peak sits on another's tail)
    typ = cesim.simulate(pred, 0.5, spacing="typical")
    for pk in typ["peaks"]:
        assert math.isclose(_apex_near(typ, pk["pos"]), 10.0, rel_tol=0.01)


def test_peak_shape_sharp_front_short_tail():
    """The shape measured on OY rs1695 T9 (medians): 10 % -> apex in about
    2.9 scans, apex -> half height in about 2 scans."""
    pos, h = 0.5, 10.0
    sc = cesim.SCAN_REL
    assert math.isclose(cesim.peak_shape(pos, pos, h), h, rel_tol=1e-3)
    for d in (1, 2, 3):
        front = cesim.peak_shape(pos - d * sc, pos, h)
        tail = cesim.peak_shape(pos + d * sc, pos, h)
        assert tail > front                    # falls faster in front

    def cross(level, step):
        d = 0.0
        while cesim.peak_shape(pos + d * sc, pos, h) > level * h:
            d += step
        return abs(d)
    assert 2.0 < cross(0.1, -0.01) < 3.5       # rise from 10 %, scans
    assert 1.5 < cross(0.5, 0.01) < 3.0        # fall to half height
    assert cesim.peak_shape(pos + 20 * sc, pos, h) < 0.01 * h   # short tail
    assert cesim.peak_shape(-5.0, pos, h) == 0.0     # far ahead: no overflow
    # the same in minutes
    m = cesim.SCAN_MIN
    assert cesim.peak_shape(30.0 + 2 * m, 30.0, h, "min") > 0.4 * h
    assert cesim.peak_shape(30.0 - 3 * m, 30.0, h, "min") < 0.1 * h


def test_stutter_and_front(pred):
    st = cesim.simulate(pred, 0.5)                     # on by default
    pk = st["peaks"][0]
    assert math.isclose(_apex_near(st, pk["pos"], 0.005), 10.0, rel_tol=0.03)
    for d, r in cesim.SATELLITES["min"]:               # satellites behind
        assert _apex_near(st, pk["pos"] + d, 0.003) > 10.0 * r * 0.9
    plain = cesim.simulate(pred, 0.5, stutter=False)
    assert _apex_near(plain, pk["pos"] + cesim.SATELLITES["min"][1][0],
                      0.003) < 0.5
    fr = cesim.simulate(pred, 0.3, front=True)
    pos = cesim.SS_POS["min"]
    assert fr["front"] == {"pos": pos, "height": cesim.SS_HEIGHT}
    assert _apex_near(fr, pos, 0.02) >= cesim.SS_HEIGHT * 0.99


def test_separation_zero_is_one_peak(pred):
    sim = cesim.simulate(pred, 0.5, separation=0.0, spacing="typical")
    assert len({round(p["pos"], 9) for p in sim["peaks"]}) == 1
    wide = cesim.simulate(pred, 0.5, separation=1.5, spacing="typical")
    assert max(p["pos"] for p in wide["peaks"]) > 1.0


def test_detection_limit_and_noise(pred):
    sim = cesim.simulate(pred, 0.05, detection=0.01)
    seen = {p["name"]: p["detected"] for p in sim["peaks"]}
    mut_homo = [p for p in sim["peaks"] if p["allele"] == "G"][0]
    assert not mut_homo["detected"]                       # 0.25 % < 1 %
    assert sum(seen.values()) == 3
    noisy = cesim.simulate(pred, 0.05, noise=True)
    assert noisy["noise_sd"] > 0
    assert math.isclose(noisy["detection_height"], 3 * noisy["noise_sd"])
    again = cesim.simulate(pred, 0.05, noise=True)
    assert noisy["y"] == again["y"]                       # seeded: repeatable


def test_indel_is_refused():
    pred = hetmelt.predict_pair(AMP, AMP[:40] + AMP[41:], clamp_side="5'")
    with pytest.raises(ValueError):
        cesim.simulate(pred)


def test_trace_csv(pred):
    sim = cesim.simulate(pred)
    text = cesim.trace_csv(sim)
    lines = text.splitlines()
    assert lines[0] == "time_min,signal"
    rel = cesim.trace_csv(cesim.simulate(pred, spacing="melting"))
    assert rel.splitlines()[0] == "relative_elution,signal"
    assert len(lines) == len(sim["x"]) + 1


def test_window_from_main_window(monkeypatch):
    pytest.importorskip("PySide6")
    from PySide6.QtWidgets import QApplication, QMessageBox
    from varmelt.gui.main import MainWindow
    from varmelt.gui.model import Item
    app = QApplication.instance() or QApplication([])
    win = MainWindow()
    told = []
    monkeypatch.setattr(QMessageBox, "information",
                        lambda *a, **k: told.append(a[2]))
    # a single sequence: no window, a message instead
    win.project.add(Item(kind="seq", name="single", seq=AMP, clamp="5'"))
    win.project.add(Item(kind="pair", name="pair", wt=AMP, mut=MUT,
                         clamp="5'"))
    for it in win.project.items:
        it.compute(win.project.na)
    win._refresh_list()
    win.list.setCurrentRow(0)
    win._open_simulated_ce()
    assert told and not getattr(win, "_cesim_dialogs", [])
    win.list.setCurrentRow(1)
    win._open_simulated_ce()
    dlg = win._cesim_dialogs[-1]
    app.processEvents()
    assert dlg.table.rowCount() == 4
    dlg.frac_spin.setValue(10.0)
    assert dlg.frac_slider.value() == 100
    shares = [dlg.table.item(r, 7).text() for r in range(4)]
    heights = sorted(float(dlg.table.item(r, 6).text()) for r in range(4))
    assert heights == [0.4, 3.6, 3.6, 32.4]
    assert sorted(shares) == ["1 %", "81 %", "9 %", "9 %"]
    dlg.frac_slider.setValue(500)
    assert math.isclose(dlg.frac_spin.value(), 50.0)
    assert dlg.table_text().count("25 %") == 4
    assert dlg.table_text().count("\t10\t") == 4
    assert not dlg.chart.grab().isNull()
    dlg.close()
    win.close()


def test_run_model_reproduces_both_runs():
    """The joint run model gives back the elution times it was fitted on:
    BRAF exon 15 (Hinselwood et al. 2005, Fig. 3) and GSTP1 rs1695 (OY
    plate T9), within 0.2 min, rms about 0.12."""
    errs = []
    for run, r in cesim.RUNS.items():
        for dtm, minutes, what in r["calibration"]:
            e = cesim.run_time(dtm, run=run) - minutes
            assert abs(e) < 0.2, what
            errs.append(e)
    assert math.sqrt(sum(e * e for e in errs) / len(errs)) < 0.13


def test_run_model_on_the_braf_d594g_example():
    from varmelt.gui.examples import braf_ctce_2005_items
    it = [i for i in braf_ctce_2005_items() if "D594G" in i.name][0]
    it.compute(0.013)
    pred = it.predicted_peaks(0.013)
    sim = cesim.simulate(pred, 0.5)
    t = {p["label"]: p["pos"] for p in sim["peaks"]}
    assert abs(t["A/A"] - 32.2) < 0.2           # wild type (peak B)
    assert abs(t["G/G"] - 31.8) < 0.2           # mutant homoduplex (A)
    assert abs(t["G\u00b7T"] - 35.0) < 0.2      # heteroduplexes (G, H)
    assert abs(t["A\u00b7C"] - 35.5) < 0.2
    wt = [p for p in sim["peaks"] if p["label"] == "A/A"][0]
    assert wt["dtm"] == 0.0


def test_run_temperature_merges_at_both_ends(pred):
    def spread(temp):
        ts = [p["pos"] for p in cesim.simulate(pred, run_temp=temp)["peaks"]]
        return max(ts) - min(ts)
    assert spread(0.0) > 1.0                    # resolved at calibration
    assert spread(-8.0) < 0.3 * spread(0.0)     # too cold: nothing melts
    assert spread(12.0) < 0.3 * spread(0.0)     # too hot: everything melts
    # homoduplexes close together, heteroduplexes well behind them
    ps = cesim.simulate(pred)["peaks"]
    homo = sorted(p["pos"] for p in ps if p["kind"] == "homoduplex")
    het = sorted(p["pos"] for p in ps if p["kind"] == "heteroduplex")
    assert het[0] - homo[1] > homo[1] - homo[0]


def test_t9_preset_and_rs1695_homoduplex_gap():
    """The T9 preset: the same dTm in T9 minutes, shorter time scale; the
    rs1695 homoduplex gap (measured 0.88 min) is no longer squeezed."""
    rs = cesim.RUNS["run_t9"]["calibration"]
    gap = cesim.run_time(0.0, run="run_t9") - cesim.run_time(3.009,
                                                            run="run_t9")
    assert 0.5 < gap < 1.0
    assert cesim.run_time(0.0, run="run_t9") < cesim.run_time(0.0)
    assert "run_t9" in cesim.SPACINGS and rs[1][1] == 22.78
