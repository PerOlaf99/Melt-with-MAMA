"""Simulated CE window: the expected CTCE electropherogram of one wt/mut SNV
pair, with a mutant-fraction slider (mass action) and a separation slider,
or of three alleles (wild type and two variants, nine duplexes) with two
fraction sliders.

Opened from the main window's **Simulated CE…** button.  Modal-less, one
window per pair; the model is :mod:`varmelt.cesim`.
"""
import bisect

from PySide6.QtCore import QPointF, QRectF, Qt
from PySide6.QtGui import (QColor, QFont, QFontMetrics, QPainter,
                           QPainterPath, QPen)
from PySide6.QtWidgets import (QApplication, QCheckBox, QComboBox, QDialog,
                               QDoubleSpinBox, QFileDialog, QGridLayout,
                               QHBoxLayout, QLabel, QPushButton, QSlider,
                               QTableWidget, QTableWidgetItem, QVBoxLayout,
                               QWidget)

from .. import cesim

#: species colours: homoduplexes blue / orange, heteroduplexes green / teal
COLOURS = {"Homo1": "#2f6fb3", "Homo2": "#d9822b", "Homo3": "#8a4fbf",
           "Hetero1": "#2e9e4a", "Hetero2": "#16877f",
           "Hetero3": "#7a8f1c", "Hetero4": "#b0527a",
           "Hetero5": "#5b6fa8", "Hetero6": "#a0672a"}
TRACE = "#1c3810"
BELOW = "#9a9a9a"


class CEChart(QWidget):
    """Draws one :func:`varmelt.cesim.simulate` result."""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.sim = None
        self.zoom = 1.0
        self.setMinimumSize(640, 340)
        self.setToolTip(
            "Simulated CTCE electropherogram.  Peak order from melting; "
            "peak sizes from mass action; spacing is the typical observed "
            "layout, not a prediction for this fragment.")

    def set_sim(self, sim):
        self.sim = sim
        self.update()

    def paintEvent(self, _evt):
        p = QPainter(self)
        p.setRenderHint(QPainter.Antialiasing)
        p.fillRect(self.rect(), QColor("#ffffff"))
        sim = self.sim
        if not sim:
            p.end()
            return
        fm = p.fontMetrics()
        left, right = 64, 16
        top, bottom = 28, 22 + 2 * fm.height()
        plot = QRectF(left, top, max(10, self.width() - left - right),
                      max(10, self.height() - top - bottom))
        xs, ys = sim["x"], sim["y"]
        x0, x1 = xs[0], xs[-1]
        # a fixed scale: the four duplexes add up to 40 (10 each at 50/50),
        # so the major peak shrinks as the fraction moves; zoom divides it
        zoom = max(1.0, self.zoom)
        base = sim["scale"] / (sim.get("injection") or 1.0)
        ymax = base * 1.08 / zoom   # fixed: more injection = taller
        ymin = -0.04 * ymax

        def px(x):
            return plot.left() + (x - x0) / (x1 - x0) * plot.width()

        def py(y):
            return plot.bottom() - (y - ymin) / (ymax - ymin) * plot.height()

        # frame and axes
        p.setPen(QPen(QColor("#9ad066"), 1))
        p.drawRect(plot)
        p.setPen(QColor("#333333"))
        for v in (0, 0.25, 0.5, 0.75, 1.0):
            v = v * base / zoom
            Y = py(v)
            p.drawLine(QPointF(plot.left() - 4, Y), QPointF(plot.left(), Y))
            s = f"{v:.3g}"
            p.drawText(QPointF(plot.left() - 6 - fm.horizontalAdvance(s),
                               Y + fm.ascent() / 2 - 1), s)
        if sim.get("unit") == "min":
            ticks = [float(m) for m in range(int(x0) + 1, int(x1) + 1)]
        else:
            ticks = [0.0, 0.25, 0.5, 0.75, 1.0]
        for t in ticks:
            X = px(t)
            p.drawLine(QPointF(X, plot.bottom()), QPointF(X, plot.bottom() + 4))
            s = f"{t:g}"
            p.drawText(QPointF(X - fm.horizontalAdvance(s) / 2,
                               plot.bottom() + 4 + fm.ascent()), s)
        note = sim["axis_note"]
        if sim.get("unit") == "min" and sim.get("run_temp"):
            note += f"; run {sim['run_temp']:+.1f} \u00b0C"
        if sim.get("spacing") == "melting" and sim.get("span_tm"):
            note += f"; 1 = {sim['span_tm']:.2f} °C"
        p.setPen(QColor("#555555"))
        p.drawText(QRectF(plot.left(), plot.bottom() + 6 + fm.height(),
                          plot.width(), fm.height() + 2),
                   Qt.AlignHCenter, "Elution →  " + note)
        p.save()
        p.translate(14, plot.center().y())
        p.rotate(-90)
        n = len(sim["peaks"])
        s = f"Signal (the {'four' if n == 4 else n} peaks add up to 40"
        inj = sim.get("injection") or 1.0
        s += ")" if inj == 1.0 else f" at normal injection; now ×{inj:g})"
        p.drawText(QPointF(-fm.horizontalAdvance(s) / 2, 0), s)
        p.restore()

        # detection limit: the height of a homoduplex at the limit
        dy = py(sim["detection_height"])
        p.setPen(QPen(QColor("#b33410"), 1, Qt.DashLine))
        p.drawLine(QPointF(plot.left(), dy), QPointF(plot.right(), dy))
        p.setPen(QColor("#b33410"))
        s = "detection limit"
        p.drawText(QPointF(plot.right() - fm.horizontalAdvance(s) - 4, dy - 3), s)
        # the trace
        path = QPainterPath()
        for i, (x, y) in enumerate(zip(xs, ys)):
            pt = QPointF(px(x), py(y))
            if i:
                path.lineTo(pt)
            else:
                path.moveTo(pt)
        p.setPen(QPen(QColor(TRACE), 1.6))
        p.save()
        p.setClipRect(plot)
        p.drawPath(path)
        p.restore()
        # on the chart itself, so a saved image carries it too
        it = QFont(p.font())
        it.setItalic(True)
        p.setFont(it)
        p.setPen(QColor("#8a6a20"))
        p.drawText(QPointF(plot.left() + 6, plot.top() + fm.ascent() + 4),
                   "Simulated: an approximation, not a measured trace")
        p.setFont(self.font())
        if self.zoom > 1:
            p.setPen(QColor("#555555"))
            s = f"height ×{self.zoom:g}: tall peaks cut off"
            p.drawText(QPointF(plot.right() - fm.horizontalAdvance(s),
                               plot.top() - 6), s)

        bold = QFont(p.font())
        bold.setBold(True)
        bfm = QFontMetrics(bold)

        def label(txt, X, ly, colour, font):
            """Text centred on X with its baseline at ly, on white."""
            m = QFontMetrics(font)
            w = m.horizontalAdvance(txt)
            box = QRectF(X - w / 2 - 2, ly - m.ascent() - 1, w + 4,
                         m.height() + 1)
            p.fillRect(box, QColor(255, 255, 255, 225))
            p.setFont(font)
            p.setPen(QColor(colour))
            p.drawText(QPointF(X - w / 2, ly), txt)
            p.setFont(self.font())

        top_line = plot.top() + bfm.height() + 2   # labels of cut-off peaks
        fixed_line = top_line + bfm.height() + 2   # primer / single strand
        if sim.get("front"):
            X = px(sim["front"]["pos"])
            Y = py(sim["front"]["height"])
            label("single strand", X, max(fixed_line, Y - 6), "#555555",
                  self.font())
        if sim.get("primer"):
            X = px(sim["primer"]["pos"])
            Y = py(sim["primer"]["height"])
            label("labelled primer", X, max(fixed_line, Y - 6), "#555555",
                  self.font())

        # labels over the peaks, each above the highest point of the trace
        # under its whole width (not only its own apex) so it never covers a
        # neighbouring peak, and stacked when labels would overlap; a peak
        # under the detection limit is labelled just above the limit line
        tx = [px(x) for x in xs]

        def trace_top(xa, xb):
            i0 = bisect.bisect_left(tx, xa)
            i1 = bisect.bisect_right(tx, xb)
            seg = ys[max(0, i0 - 1):min(len(ys), i1 + 1)]
            return py(max(seg)) if seg else plot.bottom()

        h = bfm.height()
        placed = []
        for pk in sorted(sim["peaks"], key=lambda q: q["pos"]):
            X = px(pk["pos"])
            Y = max(plot.top(), py(max(pk["height"], 0.0)))
            pct = pk["fraction"] * 100.0
            txt = f"{pk['label']}  {pk['height']:.3g}  ({pct:.3g} %)"
            if not pk["detected"]:
                txt += " (below limit)"
            w = bfm.horizontalAdvance(txt) + 6
            clear = min(Y, trace_top(X - w / 2, X + w / 2)) - 6
            ly = max(top_line, clear)
            if not pk["detected"]:
                ly = min(ly, dy - 6)
            moved = True
            while moved:          # up past every label it would overlap
                moved = False
                for (lx, lw, lyy) in placed:
                    if abs(lx - X) < (lw + w) / 2 and abs(lyy - ly) < h:
                        ly = lyy - h - 1
                        moved = True
            ly = max(h, ly)
            placed.append((X, w, ly))
            colour = COLOURS.get(pk["name"], TRACE) if pk["detected"] else BELOW
            if Y - ly > 8:
                p.setPen(QPen(QColor(colour), 1, Qt.DotLine))
                p.drawLine(QPointF(X, ly + 2), QPointF(X, Y))
            label(txt, X, ly, colour, bold)
        p.end()


class SimulatedCEDialog(QDialog):
    """The window: chart, sliders, species table."""

    def __init__(self, pred: dict, name: str, parent=None):
        super().__init__(parent)
        self.pred = pred
        self.sim = None
        self.three = pred.get("n_alleles") == 3
        self.names = pred.get("alleles") or ["wt", "mut"]
        self.setWindowTitle(f"Simulated CE (approximation) — {name}")
        self.setAttribute(Qt.WA_DeleteOnClose)
        self.resize(960, 1000 if pred.get("n_alleles") == 3 else 800)
        lay = QVBoxLayout(self)

        vs = pred.get("variants") or [pred.get("variant") or {}]
        vtxt = ", ".join(
            (f"{v['name']}: " if v.get("name") else "")
            + f"base {v.get('pos')} {v.get('ref')}&gt;{v.get('alt')}"
            for v in vs if v.get("pos"))
        head = QLabel(
            f"<b>{name}</b> &nbsp; ({vtxt}) &nbsp; predicted order: "
            f"<b>{pred['order']}</b>")
        head.setWordWrap(True)
        lay.addWidget(head)
        approx = QLabel("<b>\u26a0 " + cesim.APPROXIMATION_NOTE.split(":")[0]
                        + ":</b>" + cesim.APPROXIMATION_NOTE.split(":", 1)[1])
        approx.setWordWrap(True)
        approx.setStyleSheet("color:#7a4a00; background:#fff4d6; "
                             "border:1px solid #e0b860; padding:4px;")
        lay.addWidget(approx)
        self.basis = QLabel()
        self.basis.setWordWrap(True)
        self.basis.setStyleSheet("color:#555;")
        lay.addWidget(self.basis)
        for w in pred.get("warnings") or []:
            lab = QLabel(f"\u26a0 {w}")
            lab.setWordWrap(True)
            lab.setStyleSheet("color:#b33410;")
            lay.addWidget(lab)

        self.chart = CEChart()
        lay.addWidget(self.chart, stretch=1)

        grid = QGridLayout()
        if self.three:
            self._build_three_fractions(grid)
            row = 2
        else:
            self._build_fraction(grid)
            row = 1
        self._build_rest(grid, row, lay)

    def _build_three_fractions(self, grid):
        """Two fraction rows (the two variants); the wild type is the rest."""
        self.frac3 = []
        for r, name in enumerate(self.names[1:]):
            grid.addWidget(QLabel(f"<b>{name}</b>"), r, 0)
            sl = QSlider(Qt.Horizontal)
            sl.setRange(0, 1000)
            sl.setValue(333)
            sl.setToolTip(
                f"Share of the {name} allele (0-100 %).  Mass action over "
                "three alleles: a duplex of allele i on allele j has share "
                "f_i \u00b7 f_j, so a rare allele shows mostly in "
                "heteroduplexes with the common one.")
            sp = QDoubleSpinBox()
            sp.setRange(0.0, 100.0)
            sp.setDecimals(1)
            sp.setSingleStep(0.5)
            sp.setSuffix(" %")
            sp.setValue(33.3)
            grid.addWidget(sl, r, 1)
            grid.addWidget(sp, r, 2)
            self.frac3.append((sl, sp))
        self.wt_label = QLabel()
        grid.addWidget(self.wt_label, 0, 3)
        presets = QHBoxLayout()
        for txt, a, b in (("\u2153 each", 33.3, 33.3),
                          ("50/25/25", 25, 25), ("80/10/10", 10, 10),
                          ("90/5/5", 5, 5), ("98/1/1", 1, 1)):
            btn = QPushButton(txt)
            btn.clicked.connect(lambda _=False, a=a, b=b:
                                self._set_three(a, b))
            presets.addWidget(btn)
        grid.addLayout(presets, 1, 3)
        for k, (sl, sp) in enumerate(self.frac3):
            sl.valueChanged.connect(
                lambda v, k=k: self._set_frac3(k, v / 10.0, True))
            sp.valueChanged.connect(
                lambda v, k=k: self._set_frac3(k, v, False))

    def _set_three(self, a, b):
        for (sl, sp), v in zip(self.frac3, (a, b)):
            for w, val in ((sl, int(round(v * 10))), (sp, v)):
                w.blockSignals(True)
                w.setValue(val)
                w.blockSignals(False)
        self._refresh()

    def _set_frac3(self, k, pct, from_slider):
        """Set variant *k*'s share; the other variant gives way so the two
        stay within 100 %."""
        other = self.frac3[1 - k][1].value()
        vals = [0.0, 0.0]
        vals[k] = pct
        vals[1 - k] = min(other, 100.0 - pct)
        self._set_three(*vals)

    def fractions(self):
        """(wt, variant 1, variant 2) shares 0..1 of a three-allele window."""
        a, b = (sp.value() / 100.0 for _, sp in self.frac3)
        return (max(0.0, 1.0 - a - b), a, b)

    def _build_fraction(self, grid):
        # mutant fraction: 0..100 % in 0.1 % steps
        grid.addWidget(QLabel("<b>Mutant fraction</b>"), 0, 0)
        self.frac_slider = QSlider(Qt.Horizontal)
        self.frac_slider.setRange(0, 1000)
        self.frac_slider.setValue(500)
        self.frac_slider.setToolTip(
            "Share of the mutant allele in the sample (0-100 %).  The four "
            "duplexes follow mass action: wildtype homoduplex (1-f)², mutant "
            "homoduplex f², each heteroduplex f(1-f).")
        grid.addWidget(self.frac_slider, 0, 1)
        self.frac_spin = QDoubleSpinBox()
        self.frac_spin.setRange(0.0, 100.0)
        self.frac_spin.setDecimals(1)
        self.frac_spin.setSingleStep(0.5)
        self.frac_spin.setSuffix(" %")
        self.frac_spin.setValue(50.0)
        grid.addWidget(self.frac_spin, 0, 2)
        presets = QHBoxLayout()
        for v in (50, 25, 10, 5, 1):
            b = QPushButton(f"{v} %")
            b.setFixedWidth(52)
            b.clicked.connect(lambda _=False, v=v: self.frac_spin.setValue(v))
            presets.addWidget(b)
        grid.addLayout(presets, 0, 3)
        self.frac_slider.valueChanged.connect(
            lambda v: self._set_frac(v / 10.0, from_slider=True))
        self.frac_spin.valueChanged.connect(self._set_frac)

    def _build_rest(self, grid, row, lay):
        # one slider row: the run temperature (run model) or the separation
        # (relative spacings); each keeps its own value
        self.sep_title = QLabel()
        grid.addWidget(self.sep_title, row, 0)
        self.sep_slider = QSlider(Qt.Horizontal)
        grid.addWidget(self.sep_slider, row, 1)
        self.sep_label = QLabel()
        grid.addWidget(self.sep_label, row, 2)
        self._slider_values = {"run": 0, "rel": 100}
        self._slider_unit = None
        sp = QHBoxLayout()
        sp.addWidget(QLabel("Spacing"))
        self.spacing_combo = QComboBox()
        self.spacing_combo.addItem("Run model: BRAF 2005 run", "run")
        self.spacing_combo.addItem("Run model: OY rs1695 T9 run", "run_t9")
        self.spacing_combo.addItem("Run model: BRCA1 2007 run (48.5 °C)",
                                   "run_brca1")
        self.spacing_combo.addItem("From melting (linear in ΔTm)", "melting")
        if not self.three:
            self.spacing_combo.addItem("Typical observed layout", "typical")
        self.spacing_combo.setToolTip(
            "Run model: a duplex is slowed by the share of its melting "
            "domain that is open at the run temperature; fitted on two real "
            "CTCE runs, BRAF exon 15 (Hinselwood et al. 2005) and GSTP1 "
            "rs1695 (OY plate T9), in minutes as in either run.  "
            "From melting: each peak in proportion to its drop in Tm at the "
            "variant base.  Typical observed layout: the median spacing of "
            "published fragments (0 / 0.27 / 0.82 / 1).")
        sp.addWidget(self.spacing_combo)
        self.cyc_label = QLabel("Cycling ±")
        sp.addWidget(self.cyc_label)
        self.cyc_spin = QDoubleSpinBox()
        self.cyc_spin.setRange(0.0, cesim.CYCLE_AMP_MAX)
        self.cyc_spin.setSingleStep(0.5)
        self.cyc_spin.setDecimals(1)
        self.cyc_spin.setSuffix(" °C")
        self.cyc_spin.setToolTip(
            "How far the temperature cycles either side of the run "
            "temperature.  Narrow cycles separate strongly near the right "
            "temperature: the least stable duplex leaves the main peak "
            "first, then the next.  A wide sweep (the 2007 study used "
            "47-59 °C) covers every fragment's Tm, so gaps follow ΔTm "
            "whatever the fragment, but are smaller: with the same 20 min "
            "of cycling the 47-59 °C sweep gave 33-52 % of the 47-50 °C "
            "gaps, as this model draws.  Each run preset starts at its "
            "own (BRCA1 ±1.5; BRAF and T9 fitted as if constant).")
        sp.addWidget(self.cyc_spin)
        self._cyc_for = None
        self.hgap_label = QLabel("Heteroduplex gap ×")
        sp.addWidget(self.hgap_label)
        self.hgap_spin = QDoubleSpinBox()
        self.hgap_spin.setRange(*cesim.HET_GAP_RANGE)
        self.hgap_spin.setSingleStep(0.1)
        self.hgap_spin.setDecimals(1)
        self.hgap_spin.setToolTip(
            "Spreads the two heteroduplexes apart in Tm (around their mean) "
            "by this factor.  The computed gap between them is often only "
            "0.4-0.5 °C, so at ×1 they leave the main peak almost together.  "
            "Measured across 24 fragments (Ekstrøm et al. 2007) the gap was "
            "0.82-2.0 times the computed one (median 1.12); BRCA1 #1 2.4, "
            "where the least stable heteroduplex leaves the main peak first "
            "and the other follows, then the mutant homoduplex.  Each run "
            "preset starts at its own (BRCA1 ×2.4, BRAF and T9 ×1).")
        sp.addWidget(self.hgap_spin)
        grid.addLayout(sp, row, 3)

        opts = QHBoxLayout()
        opts.addWidget(QLabel("Detection limit"))
        self.det_spin = QDoubleSpinBox()
        self.det_spin.setRange(0.1, 20.0)
        self.det_spin.setDecimals(1)
        self.det_spin.setSingleStep(0.5)
        self.det_spin.setSuffix(" %")
        self.det_spin.setValue(0.3)
        self.det_spin.setToolTip(
            "Smallest duplex share seen at normal injection; peaks under it "
            "are marked 'below limit'.  The noise is scaled so that a peak "
            "at the limit stands three noise spreads high.  Default 0.3 %: "
            "the BRAF CTCE paper's limits were 0.31 / 0.26 / 0.1 % (V600E / "
            "V600D / D594G).")
        opts.addWidget(self.det_spin)
        opts.addSpacing(12)
        opts.addWidget(QLabel("Injection"))
        self.inj_combo = QComboBox()
        self.inj_combo.addItem("Normal (10 kV, 15 s)", 1.0)
        self.inj_combo.addItem("Double (10 kV, 30 s)", 2.0)
        self.inj_combo.setToolTip(
            "Double injection loads twice the sample: every peak twice as "
            "tall on the same noise, so half the share is seen (BRAF 2005: "
            "V600R's heteroduplexes clearly seen at 0.24 % only with double "
            "injection).  Below about 0.1 % Taq errors and sampling set the "
            "limit however much is loaded.")
        opts.addWidget(self.inj_combo)
        opts.addSpacing(12)
        opts.addWidget(QLabel("Height zoom"))
        self.zoom_spin = QDoubleSpinBox()
        self.zoom_spin.setRange(1.0, 50.0)
        self.zoom_spin.setDecimals(0)
        self.zoom_spin.setSingleStep(1.0)
        self.zoom_spin.setPrefix("×")
        self.zoom_spin.setValue(1.0)
        self.zoom_spin.setToolTip(
            "Magnify the height to see small heteroduplexes beside a large "
            "wildtype peak; the tall peaks are cut off at the top.")
        opts.addWidget(self.zoom_spin)
        self.noise_chk = QCheckBox("Noise")
        self.noise_chk.setChecked(True)
        self.stutter_chk = QCheckBox("Taq stutter / +A")
        self.stutter_chk.setChecked(True)
        sats = cesim.SATELLITES_SCANS
        self.stutter_chk.setToolTip(
            f"The satellites every real peak has (measured on OY rs1695 T9, "
            f"homo- and heteroduplexes alike): a Taq stutter / +A shoulder "
            f"of {sats[0][1]:.0%} {sats[0][0]:g} scans behind and a "
            f"satellite of {sats[1][1]:.0%} {sats[1][0]:g} scans behind.")
        self.front_chk = QCheckBox("Single-strand peak")
        self.front_chk.setToolTip(
            "A small single-strand DNA peak (marked X in the BRAF paper's "
            "Fig. 3): it does not move with temperature, the duplexes do.  "
            "Drawn as a broader, symmetric (normal) peak: single strands "
            "are not shaped by melting and re-annealing.")
        self.primer_chk = QCheckBox("Primer peak")
        self.primer_chk.setToolTip(
            "Free labelled primer left after PCR: in the three-primer system "
            "the 42-nt 6-FAM GC-clamp oligo, the same in every assay, so at "
            "about the same time in every fragment of a run; it does not move "
            "with temperature.  A two-primer design (e.g. KRAS: a labelled "
            "60-mer with the clamp and a 20-mer reverse) has another labelled "
            "primer and another position.  If the PCR used up the primer "
            "there is no such peak; free FAM or a labelled primer-dimer may "
            "show instead.  The position, 81 % of the run's unmelted time, is "
            "from Ekstrøm, Warren & Thilly 2012 (Fig. 2).")
        for c in (self.noise_chk, self.stutter_chk, self.front_chk,
                  self.primer_chk):
            opts.addWidget(c)
        opts.addStretch(1)
        grid.addLayout(opts, row + 1, 0, 1, 4)
        grid.setColumnStretch(1, 1)
        lay.addLayout(grid)

        heads = ["Peak", "Species", "Duplex", "Tm at site (°C)",
                 "ΔTm vs wild type", "Elution", "Height (sum 40 × injection)",
                 "Share"]
        if self.three:
            heads[3:3] = ["Alleles (top / bottom)", "Site (base)"]
        self.table = QTableWidget(0, len(heads))
        self.table.setHorizontalHeaderLabels(heads)
        self.table.verticalHeader().setVisible(False)
        self.table.verticalHeader().setDefaultSectionSize(
            self.fontMetrics().height() + 8)
        self.table.setEditTriggers(QTableWidget.NoEditTriggers)
        self.table.setSizeAdjustPolicy(QTableWidget.AdjustToContents)
        self.table.horizontalHeader().setStretchLastSection(True)
        lay.addWidget(self.table)

        btns = QHBoxLayout()
        b_png = QPushButton("Save image…")
        b_png.clicked.connect(self._save_png)
        b_csv = QPushButton("Save trace CSV…")
        b_csv.clicked.connect(self._save_csv)
        b_copy = QPushButton("Copy table")
        b_copy.clicked.connect(self._copy_table)
        b_close = QPushButton("Close")
        b_close.clicked.connect(self.close)
        for b in (b_png, b_csv, b_copy):
            btns.addWidget(b)
        btns.addStretch(1)
        btns.addWidget(b_close)
        lay.addLayout(btns)

        self.sep_slider.valueChanged.connect(self._refresh)
        self.spacing_combo.currentIndexChanged.connect(self._refresh)
        self.cyc_spin.valueChanged.connect(self._refresh)
        self.hgap_spin.valueChanged.connect(self._refresh)
        self.det_spin.valueChanged.connect(self._refresh)
        self.zoom_spin.valueChanged.connect(self._refresh)
        for c in (self.noise_chk, self.stutter_chk, self.front_chk,
                  self.primer_chk):
            c.toggled.connect(self._refresh)
        self.inj_combo.currentIndexChanged.connect(self._refresh)
        self._refresh()

    # ------------------------------------------------------------------ #
    def _set_frac(self, pct, from_slider=False):
        if from_slider:
            self.frac_spin.blockSignals(True)
            self.frac_spin.setValue(pct)
            self.frac_spin.blockSignals(False)
        else:
            self.frac_slider.blockSignals(True)
            self.frac_slider.setValue(int(round(pct * 10)))
            self.frac_slider.blockSignals(False)
        self._refresh()

    def _setup_slider(self, unit):
        """Point the slider row at the run temperature (run model) or the
        separation (relative spacings), keeping each one's value."""
        if unit == self._slider_unit:
            return
        if self._slider_unit is not None:
            self._slider_values[self._slider_unit] = self.sep_slider.value()
        self._slider_unit = unit
        self.sep_slider.blockSignals(True)
        if unit == "run":
            self.sep_title.setText("<b>Run temperature</b>")
            r = int(cesim.RUN_TEMP_RANGE * 10)
            self.sep_slider.setRange(-r, r)
            self.sep_slider.setToolTip(
                "The run temperature against the calibrated run, in 0.1 "
                "\u00b0C.  Colder: less melts and the duplexes run together; "
                "hotter: more melts, the heteroduplexes catch up and they "
                "merge again.")
        else:
            self.sep_title.setText("<b>Separation</b>")
            self.sep_slider.setRange(0, 150)
            self.sep_slider.setToolTip(
                "How far apart the duplexes run.  100 % = as computed; "
                "towards 0 % every duplex runs as one peak, as when the run "
                "is too cold (nothing melts) or too hot (everything "
                "melts).")
        self.sep_slider.setValue(self._slider_values[unit])
        self.sep_slider.blockSignals(False)

    def _refresh(self, *_):
        spacing = self.spacing_combo.currentData()
        is_run = spacing in cesim.RUNS
        self._setup_slider("run" if is_run else "rel")
        v = self.sep_slider.value()
        if is_run:
            self.sep_label.setText(f"{v / 10:+.1f} \u00b0C")
        else:
            self.sep_label.setText(f"{v} %")
        self.cyc_spin.setEnabled(is_run)
        self.cyc_label.setEnabled(is_run)
        if is_run and spacing != self._cyc_for:     # each preset's own
            self._cyc_for = spacing
            self.cyc_spin.blockSignals(True)
            self.cyc_spin.setValue(cesim.RUNS[spacing].get("amp", 0.0))
            self.cyc_spin.blockSignals(False)
            self.hgap_spin.blockSignals(True)
            self.hgap_spin.setValue(cesim.RUNS[spacing].get("het_gap", 1.0))
            self.hgap_spin.blockSignals(False)
        self.hgap_spin.setEnabled(is_run)
        self.hgap_label.setEnabled(is_run)
        fr = self.fractions() if self.three else None
        if self.three:
            self.wt_label.setText(f"<b>{self.names[0]}</b> (the rest): "
                                  f"{fr[0] * 100:.1f} %")
        self.sim = cesim.simulate(
            self.pred, fractions=fr,
            mut_fraction=(0.5 if self.three
                          else self.frac_spin.value() / 100.0),
            separation=v / 100.0, run_temp=v / 10.0,
            detection=self.det_spin.value() / 100.0,
            noise=self.noise_chk.isChecked(),
            stutter=self.stutter_chk.isChecked(),
            front=self.front_chk.isChecked(),
            primer=self.primer_chk.isChecked(),
            injection=self.inj_combo.currentData(),
            cycle_amp=self.cyc_spin.value() if is_run else None,
            het_gap=self.hgap_spin.value() if is_run else None,
            spacing=spacing)
        span = self.sim.get("span_tm")
        span_txt = f" (span {span:.2f} °C)" if span else ""
        if self.sim["spacing"] in cesim.RUNS:
            self.basis.setText(
                "Order from melting; sizes from mass action; times from a run "
                "model fitted on real CTCE runs (BRAF exon 15, Hinselwood et "
                "al. 2005; GSTP1 rs1695, OY plate T9; BRCA1 rs799923 run at "
                "17 temperatures, Ekstrøm et al. 2007): each species slowed "
                "by the share of its melting domain open at the run "
                "temperature.  Minutes as in the "
                f"{cesim.RUNS[self.sim['spacing']]['label']} run.  Three "
                "fragments: for others read the pattern (homoduplexes close, "
                "heteroduplexes minutes later), not the exact minutes.  "
                "The gap between the two heteroduplexes may be off: across "
                "24 published fragments it was "
                f"{cesim.HET_GAP_SPREAD[0]:g}-{cesim.HET_GAP_SPREAD[1]:g} "
                "times the computed one.")
            if cesim.run_beyond_data(self.sim["spacing"],
                                     self.sim.get("run_temp") or 0.0):
                self.basis.setText(
                    self.basis.text() + "  This hot (over ~2.7 °C above the "
                    "wild type's Tm) the model closes the gaps, but in the "
                    "BRCA1 temperature series they levelled off at about a "
                    "third of their maximum.")
        elif self.sim["spacing"] == "melting":
            self.basis.setText(
                "Order and spacing from melting: each peak elutes in "
                "proportion to its drop in Tm at the variant base"
                f"{span_txt}.  Sizes from mass action.  Across published "
                "fragments the spacing followed the calculated Tm only "
                "loosely, so read it as the expected pattern, not exact "
                "times.")
        else:
            self.basis.setText(
                "Order from melting (right for 27/27 fragments of the 2007 "
                "study); sizes from mass action; spacing is the typical "
                "observed layout, not a prediction for this fragment.")
        low = self.sim.get("below_practical") or []
        if low:
            self.basis.setText(
                self.basis.text() + f"  Below 0.1 % ({', '.join(low)}): Taq "
                "errors and sampling set the practical limit however much "
                "is injected (Hinselwood et al. 2005).")
        self.chart.zoom = self.zoom_spin.value()
        self.chart.set_sim(self.sim)
        peaks = self.sim["peaks"]
        self.table.setRowCount(len(peaks))
        for r, pk in enumerate(peaks):
            share = f"{pk['fraction'] * 100:.3g} %"
            if not pk["detected"]:
                share += "  (below limit)"
            tm = pk.get("tm_site")
            extra = ([pk.get("pair") or "", str(pk.get("site") or "")]
                     if self.three else [])
            cells = [str(r + 1), pk["name"], pk["label"], *extra,
                     f"{tm:.2f}" if isinstance(tm, (int, float)) else "",
                     f"{pk['dtm']:+.2f} °C",
                     (f"{pk['pos']:.2f} min" if self.sim["unit"] == "min"
                      else f"{pk['pos']:.3f}"),
                     f"{pk['height']:.3g}", share]
            for c, t in enumerate(cells):
                it = QTableWidgetItem(t)
                if c == 1:
                    it.setForeground(QColor(COLOURS.get(pk["name"], TRACE)))
                self.table.setItem(r, c, it)
        self.table.resizeColumnsToContents()
        h = self.table.horizontalHeader().height() + 2 * self.table.frameWidth()
        h += sum(self.table.rowHeight(r) for r in range(self.table.rowCount()))
        self.table.setFixedHeight(h + 2)

    def table_text(self) -> str:
        rows = ["\t".join(self.table.horizontalHeaderItem(c).text()
                          for c in range(self.table.columnCount()))]
        for r in range(self.table.rowCount()):
            rows.append("\t".join(self.table.item(r, c).text()
                                  for c in range(self.table.columnCount())))
        return "\n".join(rows)

    def _copy_table(self):
        QApplication.clipboard().setText(self.table_text())

    def _save_png(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save image",
                                              "simulated_ce.png",
                                              "PNG image (*.png)")
        if path:
            if not path.lower().endswith(".png"):
                path += ".png"
            self.chart.grab().save(path)

    def _save_csv(self):
        path, _ = QFileDialog.getSaveFileName(self, "Save trace",
                                              "simulated_ce.csv",
                                              "CSV (*.csv)")
        if path:
            if not path.lower().endswith(".csv"):
                path += ".csv"
            with open(path, "w", encoding="utf-8") as fh:
                fh.write(cesim.trace_csv(self.sim))
