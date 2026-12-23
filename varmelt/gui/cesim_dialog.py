"""Simulated CE window: the expected CTCE electropherogram of one wt/mut SNV
pair, with a mutant-fraction slider (mass action) and a separation slider.

Opened from the main window's **Simulated CE…** button.  Modal-less, one
window per pair; the model is :mod:`varmelt.cesim`.
"""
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
COLOURS = {"Homo1": "#2f6fb3", "Homo2": "#d9822b",
           "Hetero1": "#2e9e4a", "Hetero2": "#16877f"}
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
        ymax = sim["scale"] * 1.08 / zoom
        ymin = -0.04 * ymax

        def px(x):
            return plot.left() + (x - x0) / (x1 - x0) * plot.width()

        def py(y):
            return plot.bottom() - (y - ymin) / (ymax - ymin) * plot.height()

        # frame and axes
        p.setPen(QPen(QColor("#9ad066"), 1))
        p.drawRect(plot)
        p.setPen(QColor("#333333"))
        for v in (0, 10, 20, 30, 40):
            v = v / zoom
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
        s = "Signal (the four peaks add up to 40)"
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
        if sim.get("front"):
            X = px(sim["front"]["pos"])
            Y = py(sim["front"]["height"])
            label("single strand", X, max(top_line, Y - 6), "#555555",
                  self.font())

        # labels over the peaks (stacked when peaks are close); a peak under
        # the detection limit is labelled just above the limit line
        placed = []
        for pk in sorted(sim["peaks"], key=lambda q: q["pos"]):
            X = px(pk["pos"])
            Y = max(plot.top(), py(max(pk["height"], 0.0)))
            pct = pk["fraction"] * 100.0
            txt = f"{pk['label']}  {pk['height']:.3g}  ({pct:.3g} %)"
            if not pk["detected"]:
                txt += " (below limit)"
            w = bfm.horizontalAdvance(txt) + 6
            ly = max(top_line, Y - 6)
            if not pk["detected"]:
                ly = min(ly, dy - 6)
            for (lx, lw, lyy) in placed:
                if abs(lx - X) < (lw + w) / 2 and abs(lyy - ly) < bfm.height():
                    ly = lyy - bfm.height() - 1
            ly = max(bfm.height(), ly)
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
        self.setWindowTitle(f"Simulated CE — {name}")
        self.setAttribute(Qt.WA_DeleteOnClose)
        self.resize(920, 800)
        lay = QVBoxLayout(self)

        head = QLabel(
            f"<b>{name}</b> &nbsp; predicted order: <b>{pred['order']}</b>")
        lay.addWidget(head)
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

        # one slider row: the run temperature (run model) or the separation
        # (relative spacings); each keeps its own value
        self.sep_title = QLabel()
        grid.addWidget(self.sep_title, 1, 0)
        self.sep_slider = QSlider(Qt.Horizontal)
        grid.addWidget(self.sep_slider, 1, 1)
        self.sep_label = QLabel()
        grid.addWidget(self.sep_label, 1, 2)
        self._slider_values = {"run": 0, "rel": 100}
        self._slider_unit = None
        sp = QHBoxLayout()
        sp.addWidget(QLabel("Spacing"))
        self.spacing_combo = QComboBox()
        self.spacing_combo.addItem("Run model: BRAF 2005 run", "run")
        self.spacing_combo.addItem("Run model: OY rs1695 T9 run", "run_t9")
        self.spacing_combo.addItem("From melting (linear in ΔTm)", "melting")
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
        grid.addLayout(sp, 1, 3)

        opts = QHBoxLayout()
        opts.addWidget(QLabel("Detection limit"))
        self.det_spin = QDoubleSpinBox()
        self.det_spin.setRange(0.1, 20.0)
        self.det_spin.setDecimals(1)
        self.det_spin.setSingleStep(0.5)
        self.det_spin.setSuffix(" %")
        self.det_spin.setValue(1.0)
        self.det_spin.setToolTip(
            "Smallest duplex share taken as seen; peaks under it are marked "
            "'below limit'.  The noise is scaled so that a homoduplex at the "
            "limit stands three noise spreads high.")
        opts.addWidget(self.det_spin)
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
            "Fig. 3): it does not move with temperature, the duplexes do.")
        for c in (self.noise_chk, self.stutter_chk, self.front_chk):
            opts.addWidget(c)
        opts.addStretch(1)
        grid.addLayout(opts, 2, 0, 1, 4)
        grid.setColumnStretch(1, 1)
        lay.addLayout(grid)

        self.table = QTableWidget(0, 8)
        self.table.setHorizontalHeaderLabels(
            ["Peak", "Species", "Duplex", "Tm at site (°C)",
             "ΔTm vs wild type", "Elution", "Height (of 40)", "Share"])
        self.table.verticalHeader().setVisible(False)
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

        self.frac_slider.valueChanged.connect(
            lambda v: self._set_frac(v / 10.0, from_slider=True))
        self.frac_spin.valueChanged.connect(self._set_frac)
        self.sep_slider.valueChanged.connect(self._refresh)
        self.spacing_combo.currentIndexChanged.connect(self._refresh)
        self.det_spin.valueChanged.connect(self._refresh)
        self.zoom_spin.valueChanged.connect(self._refresh)
        for c in (self.noise_chk, self.stutter_chk, self.front_chk):
            c.toggled.connect(self._refresh)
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
        self.sim = cesim.simulate(
            self.pred, mut_fraction=self.frac_spin.value() / 100.0,
            separation=v / 100.0, run_temp=v / 10.0,
            detection=self.det_spin.value() / 100.0,
            noise=self.noise_chk.isChecked(),
            stutter=self.stutter_chk.isChecked(),
            front=self.front_chk.isChecked(),
            spacing=spacing)
        span = self.sim.get("span_tm")
        span_txt = f" (span {span:.2f} °C)" if span else ""
        if self.sim["spacing"] in cesim.RUNS:
            self.basis.setText(
                "Order from melting; sizes from mass action; times from a run "
                "model fitted on two real CTCE runs (BRAF exon 15, Hinselwood "
                "et al. 2005, and GSTP1 rs1695, OY plate T9; rms 0.12 min): "
                "each species slowed by the share of its melting domain open "
                "at the run temperature.  Minutes as in the "
                f"{cesim.RUNS[self.sim['spacing']]['label']} run.  Two "
                "fragments: for others read the pattern (homoduplexes close, "
                "heteroduplexes minutes later), not the exact minutes.")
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
        self.chart.zoom = self.zoom_spin.value()
        self.chart.set_sim(self.sim)
        peaks = self.sim["peaks"]
        self.table.setRowCount(len(peaks))
        for r, pk in enumerate(peaks):
            share = f"{pk['fraction'] * 100:.3g} %"
            if not pk["detected"]:
                share += "  (below limit)"
            tm = pk.get("tm_site")
            cells = [str(r + 1), pk["name"], pk["label"],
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
        self.table.resizeRowsToContents()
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
