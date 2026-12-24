"""In-silico CTCE: a simulated electropherogram of a wildtype/mutant SNV
fragment, to see the expected output before primers are ordered.

What is predicted
-----------------
* **Which peaks and their order** come from :func:`varmelt.hetmelt.
  predict_pair` (the most stable duplex elutes first; right for 27/27
  fragments of Ekstrøm, Bjørheim & Thilly 2007).
* **How much of each** is mass action for random re-annealing of the
  strands after the last PCR denaturation (the heteroduplex step, 95 deg C
  then 65 deg C for 30 min, in both papers below): with mutant fraction
  ``f`` and ``w = 1 - f`` a mutant strand finds a mutant partner with
  probability ``f``, so the mutant homoduplex is ``f**2``, the wildtype
  homoduplex ``w**2`` and each heteroduplex ``f * w``.  A rare allele is
  forced into heteroduplexes: at 5 % mutant its homoduplex is 0.25 %, each
  heteroduplex 4.75 % ("in samples with low mutant fractions, the
  probability of forming mutant homoduplexes ... approaches zero, thus three
  peaks are seen", Hinselwood et al. 2005).
* **Where** the peaks sit, three choices (``spacing``):

  - ``"run"`` (default) and ``"run_t9"``: a partial-melting run model
    fitted on two real CTCE runs.  A duplex is slowed by the share of its
    melting domain that is open at the run temperature,
    ``theta = 1 / (1 + exp(-(T - Tm) / W))``, and elutes at
    ``t = T0 / (1 - R * theta)`` (minutes).  ``Tm`` enters as each
    species' difference from the wildtype homoduplex at the variant base
    (``dTm``), so the wildtype is one molecule whatever the variant.
    ``R`` and ``W``, how the duplexes respond to melting, are shared by both
    runs; each run has its own time scale ``T0`` and its own run
    temperature (``s`` = run temperature - wildtype site Tm), the two
    presets:

    * ``"run"``: BRAF exon 15 (Hinselwood, Abrahamsen & Ekstrøm,
      Electrophoresis 2005, 26:2553, Fig. 3; 3' clamp, MegaBACE 1000):
      wildtype 32.2 min, D594G mutant homoduplex 31.8, heteroduplexes G.T
      35.0 and A.C 35.5, V600E mutant homoduplex 32.4 (read off the figure,
      about +-0.1 min).  The V600E heteroduplexes (A.A / T.T, no mismatch
      data) were left out.
    * ``"run_t9"``: GSTP1 rs1695 A>G, Per's primers, 5' clamp, OY plate
      T9 (``OY_rs1695_T9_270910Run01``, MegaBACE): medians of 42
      heterozygotes, scans / 105 = 21.90, 22.78, 24.64, 25.55 min (G/G,
      A/A, G.T, A.C).

    * ``"run_brca1"``: BRCA1 rs799923 T>C (target #1 of Ekstrøm, Bjørheim
      & Thilly, BMC Genet 2007, 8:54, Fig. 3), 5' clamp, MegaBACE 1000:
      the same fragment run at 17 mean temperatures 41.5-57.5 deg C
      (cycles of +-1.5), seconds from peak 1 to peaks 2, 3 and 4
      (:data:`BRCA1_SERIES`); the preset is the 48.5 deg C run (Fig. 3A).

    Joint fit (R, W shared; T0 and s per run; the BRCA1 series up to
    51.5 deg C, its run temperatures known so only one offset, the
    wildtype's site Tm on the programmed scale): R = 0.251, W = 1.47 deg C;
    BRAF T0 31.65 min, run 3.71 deg C below the wildtype's site Tm; T9 T0
    21.92 min, 2.91 below; BRAF + T9 rms 0.12 min, worst 0.17; BRCA1 rms
    23 s, wildtype site Tm 49.77 deg C (the paper's own urea estimate
    49.7).  The temperature series confirms the shape fitted on the two
    single runs (R 0.263, W 1.57 before): separations open from about
    6 deg C below the wildtype's Tm, peak about 1.3 below it (BRAF and T9
    were run 2.5 deg C colder than that), and close again above.  Two
    misfits: in BRCA1 the model gives the homoduplexes 116 s apart at best
    against 85 measured, and peak 4 255 s against 285 (the computed dTm
    ratio, not the temperature response); and from 52.5 deg C (2.7 above
    the wildtype's Tm) the measured separations level off at about a third
    of their maximum instead of closing.  Earlier, two runs only: R = 0.263,
    W = 1.57 deg C, rms 0.12 min.  Fitted on BRAF alone
    the model put the rs1695 homoduplexes 0.38 min apart against 0.88
    measured; the joint fit gives 0.64.  Each fragment's shape parameters
    alone predict the other with rms 0.17-0.27 min.  It is two fragments:
    for others the pattern (homoduplexes close, heteroduplexes minutes
    later) is what to read, not the exact minutes.  ``run_temp`` moves the
    run temperature from the preset's: colder, nothing melts and every
    duplex runs together; hotter, everything melts and they merge again
    (in the BRCA1 series only down to about a third of the maximum:
    :func:`run_beyond_data`).
  - ``"melting"``: elution in proportion to the drop in Tm at the variant
    base from the first peak, as a share of the whole span
    (``pattern_model``).
  - ``"typical"``: the median observed layout ``pattern_empirical``
    (0 / 0.27 / 0.82 / 1, Homo1 to the last heteroduplex).

  The run models give minutes; the other two relative elution (first peak = 0,
  last = 1).

Scale and shape
---------------
* Peak heights are on a fixed scale: the four duplexes always add up to
  :data:`SCALE` (40), so a 50/50 sample has four peaks of 10 and a peak's
  height is ``40 * share``.  The scale does not follow the tallest peak.
* Every peak has the CE shape: a sharp front (the sample stacks at
  injection) and a short exponential tail behind it -- an exponentially
  modified Gaussian, normalised to its apex and placed with its apex at the
  peak's time.  Its width is measured on real peaks (OY rs1695 plate T9,
  see :data:`SHAPE_SCANS`): about 3 scans from 10 % to the top, 2 back
  down to half.  All species share it, so heights stand for shares (on T9
  heights and areas gave the same shares).
* Taq stutter / +A satellites behind every peak, as on T9 (on by
  default): a shoulder of 15 % 6 scans behind and a satellite of 13 % 23
  scans behind.  The main peak keeps its 40-scale height (on T9 the main
  peaks alone gave the mass-action shares).  Optional: a static
  single-strand peak (it does not move with temperature) with a symmetric,
  broader Gaussian shape: single strands do not melt and re-anneal like
  the duplexes and are not stacked into a sharp front; a few run a long way
  through the capillary, a few nearly straight, most entangle a little, so
  their arrival times spread evenly on both sides (sigma
  :data:`SS_SIGMA_SCANS`, chosen, not measured; no Taq satellites); and
  baseline
  noise scaled so that a peak at the detection limit stands three noise
  spreads high.

Pure Python (no Qt, no numpy).  :func:`simulate` is the whole model; the
GUI (:mod:`varmelt.gui.cesim_dialog`) only draws its result.
"""
import functools
import math
import random

#: Shown with every simulation (window banner, chart, manual).
APPROXIMATION_NOTE = (
    "Approximation, not a measurement: the order of the peaks is computed "
    "from melting and their sizes from mass action, but the times come "
    "from a simple two-state run model (Ekstrøm, Warren & Thilly, "
    "Electrophoresis 2012;33:1162) fitted on three fragments: BRAF exon 15 "
    "(Hinselwood, Abrahamsen & Ekstrøm, Electrophoresis 2005;26:2553), "
    "BRCA1 rs799923 at 17 temperatures (Ekstrøm, Bjørheim & Thilly, BMC "
    "Genet 2007;8:54) and GSTP1 rs1695 (OY plate T9, unpublished).  Real "
    "fragments can differ by minutes; across the 24 fragments of the 2007 "
    "study the gap between the heteroduplexes was 0.82-2 times the computed "
    "one.  Peak shape, primer and noise are typical, not this assay's.  "
    "Use it to judge the pattern to expect, and check it on a real run.")

#: Sum of the four duplex peak heights (each 10 for a 50/50 sample).
SCALE = 40.0

#: Run model, fitted jointly on BRAF exon 15 (Hinselwood et al. 2005,
#: Fig. 3) and GSTP1 rs1695 (OY plate T9).  Shared by both runs:
RUN_R = 0.2511        # slowing of a fully melted domain
RUN_W = 1.4706        # deg C, width of the melting transition
RUN_TEMP_RANGE = 12.0  # deg C, run_temp is clamped to +- this
#: Per run: T0 (min, elution with nothing melted), s (deg C, run
#: temperature - wildtype site Tm), and the times fitted on
#: (dTm from wildtype, min, what).
RUNS = {
    "run": {
        "label": "BRAF exon 15, Hinselwood et al. 2005",
        "t0": 31.645, "s": -3.707,
        "calibration": (
            (0.0, 32.2, "BRAF wildtype homoduplex"),
            (2.834, 31.8, "BRAF D594G mutant homoduplex G/G"),
            (-2.896, 35.0, "BRAF D594G heteroduplex G.T"),
            (-3.377, 35.5, "BRAF D594G heteroduplex A.C"),
            (-0.468, 32.4, "BRAF V600E mutant homoduplex A/A"))},
    "run_t9": {
        "label": "GSTP1 rs1695, OY plate T9",
        "t0": 21.917, "s": -2.912,
        "calibration": (
            (3.009, 21.90, "rs1695 G/G (Homo1)"),
            (0.0, 22.78, "rs1695 A/A wildtype (Homo2)"),
            (-2.690, 24.64, "rs1695 G.T (Het1)"),
            (-3.228, 25.55, "rs1695 A.C (Het2)"))},
    "run_brca1": {
        "label": "BRCA1 rs799923, Ekstrøm et al. 2007, 48.5 °C",
        "t0": 24.809, "s": 48.5 - 49.775, "amp": 1.5, "het_gap": 2.4,
        "calibration": (
            (0.0, 26.9, "BRCA1 #1 wildtype homoduplex (peak 1)"),
            (-1.508, 28.2, "BRCA1 #1 mutant homoduplex (peak 2)"),
            (-3.210, 30.4, "BRCA1 #1 heteroduplex T.G (peak 3)"),
            (-3.579, 31.5, "BRCA1 #1 heteroduplex C.A (peak 4)"))},
}
#: Ekstrøm, Bjørheim & Thilly 2007 (BMC Genet 8:54) Fig. 3B: BRCA1 target
#: #1 (rs799923 T>C, 5' clamp, MegaBACE 1000, 7 M urea LPA, 133 V/cm) run
#: at 17 mean temperatures, twenty one-minute cycles of +-1.5 deg C.
#: Seconds between peak 1 (wildtype) and peaks 2, 3, 4, read off the figure
#: (about +-5 s).  The wildtype's site Tm on this programmed scale is
#: fitted at 49.77 deg C (the paper: 70.7 - 21 = 49.7 in urea).  Fitted up
#: to 51.5 deg C; from 52.5 the separations level off at about a third of
#: their maximum, which this one-domain model does not draw.
BRCA1_SERIES = {
    "temps": tuple(41.5 + i for i in range(17)),
    "d21": (0, 0, 2, 10, 24, 47, 69, 80, 85, 74, 65, 37, 37, 33, 32, 31, 30),
    "d31": (0, 2, 17, 48, 98, 157, 199, 209, 181, 163, 137, 84, 83, 79, 77,
            72, 59),
    "d41": (0, 9, 44, 98, 176, 248, 285, 280, 232, 210, 174, 113, 114, 108,
            101, 86, 66),
    "dtm": (-1.508, -3.210, -3.579), "tm_wt": 49.775, "fitted_to": 51.5}
#: Above this (run temperature - wildtype site Tm, deg C) the BRCA1 series
#: levelled off instead of closing: the model is not backed there.
RUN_PLATEAU_S = 2.7
#: Across the 24 fragments of Ekstrøm et al. 2007 (Figs 5-6, positions
#: taken from the PDF's drawing), the measured gap between the two
#: heteroduplexes was 0.82-2.0 times the one from the computed dTm (middle
#: half; median 1.12, single-domain fragments 0.86): no general bias, but
#: fragment by fragment it may be off by that much.
HET_GAP_SPREAD = (0.82, 2.0)
#: Range of the heteroduplex-gap control: the two heteroduplexes' dTm
#: spread apart (or together) by this factor around their mean.  Each run
#: preset starts at its own (BRCA1 2.4: its gap in the 2007 wide sweep was
#: 2.4 times the computed one; with it the BRCA1 series puts the least
#: stable heteroduplex out first and the other after it, as measured, rms
#: 23 -> 18 s; BRAF and T9 1).
HET_GAP_RANGE = (0.8, 2.5)
#: Upper limit of the cycling control (deg C either side); the 2007
#: 27-fragment runs used +-6 (47-59 deg C).
CYCLE_AMP_MAX = 6.0
#: The BRAF preset, kept under the old names.
RUN_T0 = RUNS["run"]["t0"]
RUN_S = RUNS["run"]["s"]
RUN_CALIBRATION = RUNS["run"]["calibration"]

#: Peak shape measured on real CTCE peaks: OY rs1695 plate T9
#: (OY_rs1695_T9_270910Run01, MegaBACE, 1.75 scans/s), 198 sample peaks
#: with signal/noise > 30, each fitted as three copies of one shape: the
#: main peak, a Taq stutter / +A shoulder and a far satellite.  Medians, in
#: scans: front sigma 0.9, tail tau 2.7; shoulder 15 % of the main peak
#: 6.4 scans behind, far satellite 18 % (area; spread over 18-28 scans,
#: drawn 13 % high) 23 scans behind (R^2 0.96-0.98).
#: Homo- and heteroduplexes alike: heteroduplexes are slightly wider
#: (sigma 1.0 against 0.83) and carry the same satellites.  Directly: 10 %
#: -> apex in 2.9 scans, apex -> half height in 2.0.  The main peaks alone
#: gave the mass-action shares in 42 heterozygotes (0.24/0.26/0.25/0.25).
#: One scan is 1/105 min; on the
#: relative axis one scan is 1/390 of the span (OY: Homo1 -> last
#: heteroduplex 390 scans).
SCAN_MIN = 1.0 / (1.75 * 60.0)
SCAN_REL = 1.0 / 390.0
SHAPE_SCANS = (0.9, 2.7)
SHAPE = {"min": tuple(v * SCAN_MIN for v in SHAPE_SCANS),
         "rel": tuple(v * SCAN_REL for v in SHAPE_SCANS)}
#: Satellites of every peak, (scans behind, height against the main peak):
#: the Taq stutter / +A shoulder and the far satellite, as on T9.
SATELLITES_SCANS = ((6.4, 0.15), (23.0, 0.13))
SATELLITES = {unit: tuple((d * sc, r) for d, r in SATELLITES_SCANS)
              for unit, sc in (("min", SCAN_MIN), ("rel", SCAN_REL))}
#: Static single-strand peak: where (per unit) and how high.
SS_POS = {"min": 33.3, "rel": -0.30}   # min: in the BRAF run (x T0/31.589)
SS_HEIGHT = 4.0
#: Single-strand peak width: a Gaussian sigma in scans (duplexes: 0.9 with
#: a tail).  A chosen value, not measured.
SS_SIGMA_SCANS = 5.0
#: Labelled primer peak: the free 6-FAM GC-clamp oligo of the three-primer
#: system (Hinselwood et al. 2005: 6-FAM on the 5' end of the clamp).  The
#: same molecule in every assay, so it runs at about the same time in every
#: fragment of a run and does not move with temperature.  Where it runs is
#: from Ekstrøm, Warren & Thilly 2012 (Electrophoresis 33:1162, Fig. 2,
#: MegaBACE, 400 mm to the detector): residual 42-mer primer at about
#: 17 min against about 21 min for the annealed 122/142 bp fragments at
#: 35 deg C, so 0.81 of the unmelted time T0 (read off the figure).  The OY
#: T9 traces show no consistent early peak, perhaps because the PCR used the
#: primer up; then free FAM or a labelled primer-dimer may show instead.  A two-primer
#: design (KRAS: labelled 60-mer with the clamp, 20-mer reverse) has another
#: labelled primer and position.  A fraction of the run's T0 (minutes) or a
#: place on the relative axis, height and Gaussian sigma in scans.
PRIMER_POS = {"min": 0.81, "rel": -0.40}
PRIMER_HEIGHT = 20.0
PRIMER_SIGMA_SCANS = 2.0
#: Injection: the share of sample loaded against normal (10 kV for 15 s).
#: Double (30 s) loads twice as much: twice the signal on the same noise,
#: so half the share is seen (2005: V600R clearly seen at 0.24 % only with
#: double injection; LODs 0.31 / 0.26 / 0.1 % for V600E / V600D / D594G).
INJECTIONS = {"normal": 1.0, "double": 2.0}
#: Below this allele share Taq errors and sampling (Poisson) set the
#: practical limit, however much is injected (2005: practical LOD 1e-3).
PRACTICAL_LOD = 0.001
#: x range drawn (per unit), and points.
#: (minutes: around the peaks, at least MIN_SPAN wide)
X_RANGE = {"rel": (-0.45, 1.35)}
MIN_SPAN = 6.0
N_POINTS = 3400      # relative axis; minutes: four points per scan
#: Where the duplexes collapse to at zero separation (relative modes).
CENTRE = 0.45

SPACINGS = ("run", "run_t9", "run_brca1", "melting", "typical")
AXIS_NOTES = {
    "run": "elution time (min), run model; times as in the BRAF exon 15 "
           "run (Hinselwood et al. 2005)",
    "run_t9": "elution time (min), run model; times as in the OY rs1695 "
              "T9 run (scans / 105)",
    "run_brca1": "elution time (min), run model; times as in the BRCA1 run "
                 "at 48.5 \u00b0C (Ekstrøm et al. 2007)",
    "melting": "relative elution (first peak = 0, last = 1), in proportion "
               "to the drop in Tm at the variant base",
    "typical": "relative elution (Homo1 = 0, last heteroduplex = 1): the "
               "typical observed layout"}


def mass_action(mut_fraction: float) -> dict:
    """Shares of the four duplexes after random re-annealing of a mix with
    *mut_fraction* (0..1) of the mutant allele:
    ``{"wt_homo", "mut_homo", "het"}`` (``het`` is each of the two)."""
    f = min(1.0, max(0.0, float(mut_fraction)))
    w = 1.0 - f
    return {"wt_homo": w * w, "mut_homo": f * f, "het": f * w}


def run_time(dtm: float, run_temp: float = 0.0, run: str = "run",
             amp: float | None = None) -> float:
    """Elution time (min) in the run preset *run* (``"run"`` BRAF 2005,
    ``"run_t9"`` OY rs1695 T9) of a duplex whose Tm at the variant base is
    *dtm* deg C above the wildtype's (negative: less stable), with the run
    *run_temp* deg C warmer than the preset, the temperature cycling
    +-*amp* deg C around it (None: the preset's own, 0 for BRAF and T9,
    1.5 for BRCA1).  Cycling is averaged as an even spread over the range:
    the chamber ramps linearly up and down (0.14 / 0.06 deg C/s, Ekstrøm,
    Warren & Thilly 2012), so it spends the same time at each temperature."""
    r = RUNS[run]
    s = r["s"] + max(-RUN_TEMP_RANGE, min(RUN_TEMP_RANGE, float(run_temp)))
    amp = r.get("amp", 0.0) if amp is None else max(0.0, float(amp))
    us = [amp * (2 * i / 30 - 1) for i in range(31)] if amp else [0.0]
    theta = 0.0
    for u in us:                 # mean over a temperature cycle of +-amp
        z = max(-700.0, min(700.0, (s + u - dtm) / RUN_W))
        theta += 1.0 / (1.0 + math.exp(-z))
    theta /= len(us)
    return r["t0"] / (1.0 - RUN_R * theta)


def run_beyond_data(run: str, run_temp: float) -> bool:
    """True if the run is hotter than the measured temperature series backs:
    there the separations level off rather than closing as drawn."""
    return RUNS[run]["s"] + float(run_temp) > RUN_PLATEAU_S


def _emg(t, sigma, tau):
    """Exponentially modified Gaussian (unit area) at *t* from the Gaussian
    centre; computed without overflow far ahead of the peak."""
    lam = 1.0 / tau
    z = (sigma * lam - t / sigma) / math.sqrt(2.0)
    a = lam * (0.5 * lam * sigma * sigma - t)
    if z < 5.0:
        return 0.5 * lam * math.exp(a) * math.erfc(z) if a < 700 else 0.0
    # erfc(z) ~ exp(-z^2) / (z sqrt(pi)) * (1 - 1/(2z^2) + 3/(4z^4))
    corr = 1.0 - 1.0 / (2 * z * z) + 3.0 / (4 * z ** 4)
    return 0.5 * lam * math.exp(a - z * z) / (z * math.sqrt(math.pi)) * corr


@functools.lru_cache(maxsize=8)
def _apex(sigma, tau):
    """(offset of the apex from the Gaussian centre, value there)."""
    best = (0.0, 0.0)
    for i in range(4001):
        t = -2 * sigma + i * (4 * sigma + 2 * tau) / 4000.0
        v = _emg(t, sigma, tau)
        if v > best[1]:
            best = (t, v)
    return best


def peak_shape(x, pos, height, unit="rel"):
    """The CE peak of *height* with its apex at *pos*, at *x* (*unit*
    "min" or "rel" picks the width)."""
    if height <= 0:
        return 0.0
    sigma, tau = SHAPE[unit]
    off, top = _apex(sigma, tau)
    t = x - pos + off
    if t < -8 * sigma or t > 30 * tau:
        return 0.0
    return height * _emg(t, sigma, tau) / top


def mass_action3(fractions) -> list:
    """Allele shares (wt, mut1, mut2), normalised to add up to 1, for a
    three-allele sample; a duplex of allele *i* on top of allele *j* then
    has share ``f[i] * f[j]`` (homoduplex ``f[i]**2``; the nine add up
    to 1)."""
    f = [max(0.0, float(x)) for x in fractions]
    tot = sum(f)
    if len(f) != 3 or tot <= 0:
        raise ValueError("three allele fractions, not all zero, are needed")
    return [x / tot for x in f]


def simulate(pred: dict, mut_fraction: float = 0.5, separation: float = 1.0,
             detection: float = 0.01, noise: bool = False,
             stutter: bool = True, front: bool = False,
             seed: int = 1, spacing: str = "run",
             run_temp: float = 0.0, fractions=None, primer: bool = False,
             injection: float = 1.0, cycle_amp: float | None = None,
             het_gap: float | None = None) -> dict:
    """Simulated CTCE trace of the SNV prediction *pred*
    (:func:`varmelt.hetmelt.predict_pair`).

    A three-allele prediction (:func:`varmelt.hetmelt.predict_three`,
    ``n_alleles`` 3) takes *fractions* ``(wt, mut1, mut2)`` instead of
    *mut_fraction* (default a third each); its nine peaks add up to
    :data:`SCALE`, and the typical layout (four peaks) does not apply.

    *mut_fraction*: mutant allele share 0..1.  *spacing*: ``"run"``,
    ``"run_t9"`` or ``"run_brca1"`` (run model with the BRAF 2005, the OY
    T9 or the BRCA1 2007 run's times,
    minutes; *run_temp* deg C warmer or colder than
    calibrated), ``"melting"`` or ``"typical"`` (relative elution;
    *separation* 1 = as computed, 0 = every duplex in one peak, up to 1.5).
    *detection*: the smallest share taken as seen (0.01 = 1 %); peaks under
    it are flagged.  *front*: add the static single-strand peak.  *primer*:
    add the labelled-primer peak (position chosen, see :data:`PRIMER_POS`).
    *injection*: sample loaded against normal (2 = double injection time):
    every peak that much taller, the noise the same, so a peak is seen when
    ``fraction * injection >= detection``.  *het_gap* (run model only):
    the two heteroduplexes of a pair drawn that many times further apart in
    Tm around their mean (None: the preset's own, see :data:`HET_GAP_RANGE`);
    each peak's ``dtm`` stays the computed one, ``dtm_run`` is the one drawn.

    Returns ``{"x", "y", "unit", "peaks", "front", "noise_sd",
    "detection_height", "scale", "spacing", "span_tm", "run_temp",
    "axis_note", "order", "warnings"}``; each peak: ``name``, ``label``,
    ``kind``, ``allele``, ``tm_site``, ``dtm`` (deg C from the wildtype),
    ``pos`` (drawn time), ``fraction``, ``height`` (``SCALE * fraction``),
    ``detected``.  Raises ``ValueError`` for an indel (no heteroduplex
    model) or an unknown *spacing*."""
    three = bool(pred) and pred.get("n_alleles") == 3
    if three and spacing == "typical":
        raise ValueError("the typical observed layout is for four peaks; "
                         "use a run model or the melting spacing for three "
                         "alleles")
    if not pred or not (pred.get("pattern_empirical") or three):
        raise ValueError("simulated CE needs a single-base (SNV) wt/mut "
                         "pair: indels and tandem changes have no "
                         "heteroduplex model")
    if spacing not in SPACINGS:
        raise ValueError(f"spacing must be one of {', '.join(SPACINGS)}")
    is_run = spacing in RUNS
    unit = "min" if is_run else "rel"
    inj = max(0.1, float(injection))
    ref = (pred.get("variant") or {}).get("ref")
    amounts = mass_action(mut_fraction)
    f3 = mass_action3(fractions if fractions is not None
                      else (1, 1, 1)) if three else None
    species = pred["species"]
    tms = [s.get("tm_site") for s in species]
    span_tm = (max(tms) - min(tms)) if all(
        isinstance(t, (int, float)) for t in tms) else None
    wt_tm = next((s["tm_site"] for s in species if s["kind"] == "homoduplex"
                  and s.get("allele") == ref), tms[0])
    if three:
        dts = [s["dtm"] for s in species]
        span_tm = max(dts) - min(dts)
    sep = min(1.5, max(0.0, float(separation)))
    by_name = dict(zip(("Homo1", "Homo2", "Hetero1", "Hetero2"),
                       pred.get("pattern_empirical") or ()))
    model = pred.get("pattern_model") or []
    gap = (RUNS[spacing].get("het_gap", 1.0) if het_gap is None
           else float(het_gap)) if is_run else None
    if gap is not None:
        gap = min(HET_GAP_RANGE[1], max(HET_GAP_RANGE[0], gap))
    peaks = []
    for k, s in enumerate(species):
        if three:
            a, b = s["alleles"]
            frac = f3[a] * f3[b]
            dtm = s["dtm"]
        else:
            if s["kind"] == "homoduplex":
                frac = amounts["wt_homo"] if s["allele"] == ref \
                    else amounts["mut_homo"]
            else:
                frac = amounts["het"]
            dtm = (s["tm_site"] - wt_tm) if isinstance(
                s.get("tm_site"), (int, float)) else 0.0
        if is_run:
            pos = None           # after the heteroduplex gap, below
        else:
            base = model[k] if spacing == "melting" and k < len(model) \
                else by_name.get(s["name"], CENTRE)
            pos = CENTRE + sep * (base - CENTRE)
        peaks.append({
            "name": s["name"], "label": s["label"], "kind": s["kind"],
            "allele": s.get("allele"), "tm_site": s.get("tm_site"),
            "dtm": dtm, "dtm_run": dtm, "pos": pos, "fraction": frac,
            "pair": s.get("pair"), "site": s.get("site"),
            "height": SCALE * frac * inj, "detected": frac * inj >= detection,
        })
    if is_run:
        groups = {}
        for pk, s in zip(peaks, species):
            if pk["kind"] == "heteroduplex":
                groups.setdefault(tuple(s.get("alleles") or ()), []).append(pk)
        for g in groups.values():
            if len(g) == 2 and gap != 1.0:
                m = (g[0]["dtm"] + g[1]["dtm"]) / 2.0
                for pk in g:
                    pk["dtm_run"] = m + gap * (pk["dtm"] - m)
        for pk in peaks:
            pk["pos"] = run_time(pk["dtm_run"], run_temp, spacing, cycle_amp)
    pr_pos = (PRIMER_POS["min"] * RUNS[spacing]["t0"] if is_run
              else PRIMER_POS["rel"])
    ss_pos = (SS_POS["min"] * RUNS[spacing]["t0"] / RUNS["run"]["t0"]
              if is_run else SS_POS["rel"])
    if is_run:
        ts = [pk["pos"] for pk in peaks] + ([ss_pos] if front else []) \
            + ([pr_pos] if primer else [])
        x0 = min(ts) - 1.2
        x1 = max(max(ts) + 1.6, x0 + MIN_SPAN)
        n_pts = int((x1 - x0) / SCAN_MIN * 4) + 1
    else:
        x0, x1 = X_RANGE[unit]
        n_pts = N_POINTS
    step = (x1 - x0) / (n_pts - 1)
    xs = [x0 + i * step for i in range(n_pts)]
    ys = [0.0] * n_pts
    sigma, tau = SHAPE[unit]

    def add(pos, height):
        if height <= 0:
            return
        i0 = max(0, int((pos - 10 * sigma - x0) / step))
        i1 = min(n_pts, int((pos + 32 * tau - x0) / step) + 2)
        for i in range(i0, i1):
            ys[i] += peak_shape(xs[i], pos, height, unit)

    for pk in peaks:
        add(pk["pos"], pk["height"])
        if stutter:
            for d, r in SATELLITES[unit]:
                add(pk["pos"] + d, pk["height"] * r)
    def gauss(pos, height, sigma_scans):
        sd_g = sigma_scans * (SCAN_MIN if is_run else SCAN_REL)
        i0 = max(0, int((pos - 6 * sd_g - x0) / step))
        i1 = min(n_pts, int((pos + 6 * sd_g - x0) / step) + 2)
        for i in range(i0, i1):
            ys[i] += height * math.exp(-0.5 * ((xs[i] - pos) / sd_g) ** 2)

    if front:
        gauss(ss_pos, SS_HEIGHT * inj, SS_SIGMA_SCANS)
    if primer:
        gauss(pr_pos, PRIMER_HEIGHT * inj, PRIMER_SIGMA_SCANS)
    det_h = SCALE * max(detection, 1e-6)
    sd = det_h / 3.0
    if noise:
        rnd = random.Random(seed)
        ys = [y + rnd.gauss(0.0, sd) for y in ys]
    return {"x": xs, "y": ys, "unit": unit, "peaks": peaks,
            "front": ({"pos": ss_pos, "height": SS_HEIGHT * inj}
                      if front else None),
            "primer": ({"pos": pr_pos, "height": PRIMER_HEIGHT * inj}
                       if primer else None),
            "injection": inj,
            "below_practical": [
                name for name, f in (
                    zip(pred.get("alleles") or (), f3) if three else
                    (("mutant", min(1.0, max(0.0, float(mut_fraction)))),
                     ("wildtype",
                      1.0 - min(1.0, max(0.0, float(mut_fraction))))))
                if 0 < f < PRACTICAL_LOD],
            "noise_sd": sd if noise else 0.0,
            "detection_height": det_h,
            "scale": SCALE * inj,
            "spacing": spacing,
            "span_tm": span_tm,
            "run_temp": float(run_temp) if is_run else None,
            "cycle_amp": ((RUNS[spacing].get("amp", 0.0) if cycle_amp is None
                           else float(cycle_amp)) if is_run else None),
            "het_gap": gap,
            "axis_note": AXIS_NOTES[spacing],
            "order": pred.get("order", ""),
            "warnings": list(pred.get("warnings") or []),
            "n_alleles": 3 if three else 2,
            "fractions": f3}


def trace_csv(sim: dict) -> str:
    """The simulated trace as CSV text (time in minutes or relative
    elution, signal on the 40-scale)."""
    head = "time_min" if sim.get("unit") == "min" else "relative_elution"
    rows = [f"{head},signal"]
    rows += [f"{x:.4f},{y:.6f}" for x, y in zip(sim["x"], sim["y"])]
    return "\n".join(rows) + "\n"
