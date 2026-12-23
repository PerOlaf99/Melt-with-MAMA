# MeltScope handoff

## 2026-12-23 (home): Simulated CE window, boxed Heteroduplexes tick — where to pick up

Branch `main`, **commits NOT pushed** from `fb07632` (Heteroduplexes tick
in a framed box), `da84544` (Simulated CE) on, incl. the T9 peak shape. The home PC's GitHub key is
Limoncello's deploy key, read-only here; push from a machine with write
access first, or the work copy diverges. Tests: 191 pass
(`QT_QPA_PLATFORM=offscreen .venv/bin/python -m pytest -q`, ~4 min).

### Done
- **Heteroduplexes tick** sits in a framed green box (grey while it cannot
  be used), so it reads as a control next to − / + / Reset.
- **Simulated CE** (`varmelt/cesim.py`, pure Python; window
  `varmelt/gui/cesim_dialog.py`; button **Simulated CE…** beside
  Heteroduplexes, Design ▸ Simulated CE of the selected pair…, Ctrl+E): the
  expected electropherogram of a selected wt/mut SNV pair before primers are
  ordered.
  - Order from `hetmelt`; amounts from mass action for random re-annealing
    (mutant homo f², wt homo (1−f)², each het f(1−f)); fixed height scale,
    the four peaks always add up to 40 (10 each at 50/50; 95/5 →
    36.1 / 0.1 / 1.9 / 1.9). Per pointed out the earlier window autoscaled
    to the tallest peak, which hid this.
  - CE peak shape: exponentially modified Gaussian (sharp front from
    stacking at injection, tail behind), normalised to its apex.
  - **Spacing, default "Run model (BRAF 2005 calibration)"**: t = T0 /
    (1 − R·θ), θ = logistic((T_run − Tm)/W), Tm as each species' ΔTm at the
    variant base from the wild type (the site Tm of the same wt molecule
    differs between pairs, so absolute site Tm cannot be used). Fitted on
    BRAF exon 15 times read off Hinselwood, Abrahamsen & Ekstrøm 2005
    (Electrophoresis 26:2553) Fig. 3: wt 32.2, D594G mut homo 31.8, hets
    35.0 / 35.5, V600E mut homo 32.4 min → T0 31.78 min, R 0.133, W 0.94 °C,
    run 2.13 °C below wt site Tm; within 0.01 min (4 parameters, 5 points;
    a straight line in ΔTm fitted twice as badly). The slider is then
    **Run temperature**: colder → all run together, hotter → merge again.
    Fig. 2B of the paper (homoduplex Δelution linear in calculated ΔTm,
    R² 0.96) agrees with the homoduplex part.
  - Other spacings: "From melting (linear in ΔTm)" (`pattern_model`) and
    "Typical observed layout" (0 / 0.27 / 0.82 / 1), relative axis, slider =
    Separation.
  - Controls: mutant fraction slider + 50/25/10/5/1 % buttons, detection
    limit (1 % default; dashed line, peaks below greyed), height zoom ×1-50,
    noise, Taq stutter / +A, static single-strand peak. Table: Tm at site,
    ΔTm vs wild type, elution, height (of 40), share. Save image / trace CSV
    / copy table. Manual: help section on the heteroduplex curves.
  - Tests: `tests/test_cesim.py` (14), incl. the calibration times and the
    D594G example.

- **Peak shape measured on real peaks** (OY rs1695 plate T9,
  `OY_rs1695_T9_270910Run01`, 198 peaks SNR > 30, three copies of one EMG
  shape, R² 0.96-0.98): sigma 0.9 scans, tail tau 2.7, Taq stutter / +A
  shoulder 15 % 6.4 scans behind, far satellite (area 18 %, spread 18-28
  scans, drawn 13 % high) 23 scans behind; 1 scan = 1/105 min, 1/390 of the
  relative span. Heteroduplexes look like homoduplexes (same satellites,
  sigma 1.0 vs 0.83). Satellites on by default; the main peak keeps the
  40-scale height. Main peaks alone gave mass-action shares in 42
  heterozygotes (0.24/0.26/0.25/0.25); heteroduplexes average 0.88 of the
  homoduplex geometric mean. Scripts were in the home scratchpad (not
  kept): rerun the measurement on other plates if needed.
- **rs1695 fragment** (Per's primers TGGTGGACATGGTGAATGACG* clamp /
  TGCAGATGCTCACATAGTTGG; hg38 chr11:67,585,171-67,585,254, 84 bp, A>G at
  48, 5' clamp): order G/G, A/A, G·T, A·C — right on T9 (A/A = Homo2, the
  common hom-2). Run model from Homo1: +0.38 / +2.96 / +3.57 min; T9
  measured +0.90 / +2.85 / +3.72. Hets good, homoduplex gap too small.
  Project file on the home PC: `~/rs1695_GSTP1_CTCE.json` (MeltScope's
  default clamp; OY's clamp sequence not known).

### Known limits / next
- Calibrated on one fragment's run: other fragments / conditions shift the
  times; trust the pattern (homos together, hets minutes later).
- A↔T SNPs: no A·A / T·T mismatch data, both hets get the placeholder and
  one time, too late (V600E model 36.4 min vs observed 34.0 / 34.4).
- **Run model refitted on BRAF + rs1695 T9 together** (later on
  12-23): R 0.263 and W 1.57 °C shared; per run T0 and run temperature —
  BRAF T0 31.59 min, s −3.83 °C; T9 T0 21.87 min (scans/105), s −3.01 °C.
  9 times, rms 0.12 min, worst 0.16; rs1695 homoduplex gap 0.64 min (0.88
  measured; BRAF-only gave 0.38). Each fragment's R, W alone predicts the
  other with rms 0.17–0.27. Two Spacing presets: "Run model: BRAF 2005
  run" (`run`, default) and "Run model: OY rs1695 T9 run" (`run_t9`);
  `cesim.RUNS` holds both with their calibration times. Minutes axis now
  follows the peaks; run temperature ±12 °C (with W 1.57 a warmer run first
  spreads, merges only at ~+12). Next: a third fragment with known times.
- KRAS 2003 (Bjørheim et al., Electrophoresis 24:63) was read but not used
  for fitting: its Fig. 1 relative stabilities and peak order agree, but no
  reliable peak times can be read. More fragments (exported traces or peak
  tables from real runs) would let the run model be fitted across
  fragments — the next step if Per sends them.
- Next, if Per wants it (Per asked whether three variants can be simulated;
  two alleles were built first): three alleles (3 homo + 6 hets, triangle
  or two sliders for the fractions, co-elution flagged), then a design
  ranking by heteroduplex separation. Ideas also offered: export a simulated
  run for Limoncello, overlay a real trace, pool mode.


## 2026-12-22: heteroduplexes, 3' clamp fix, BRAF example (0.4.1) — where to pick up

Branch `main`, all pushed (`fe8daf9`, `c2b695e`, `a65fe41`, `e6eb8d1`).
Tests: `QT_QPA_PLATFORM=offscreen .venv/bin/python -m pytest -q` (177 pass,
~2.5 min). varmelt is not pip-installed: run from the repo root.

### Done
- **rsID fix:** `dbsnp.resolve` returns 1-based positions; CLI and web check
  the reference allele (`tests/test_refcheck.py`).
- **Predicted CTCE peaks** (`varmelt/hetmelt.py`, CLI `python -m
  varmelt.peaks ... --json`, used by Limoncello): order and identity of the
  four peaks of a heterozygote; info-panel line in the GUI.
- **Heteroduplexes tick box** above the melt chart: the two heteroduplex
  melting maps per plotted wt/mut pair (dotted = first-eluting, dash-dot =
  second), legend gives the predicted order. Only with 1-2 pairs plotted
  (greyed out with a tooltip at 3+; the tick is remembered). Cached.
- **Mismatch values:** `kras-fit` (default; one ΔΔG per mismatch type fitted
  on KRAS exon 1) or `santalucia-nn` (published context-dependent
  nearest-neighbour stacks from primer3's tables, embedded;
  `--mismatch-params`). The GUI uses kras-fit.
- **3' clamp orientation:** the clamp oligo is a 5' tail on the primer that
  carries it; with a 3' clamp the top strand ends with its reverse
  complement. `primers.clamped()` / `clamp_on_top()` are now used by the
  melting maps, ΔTm, Δarea, dip check, webapp and hetmelt alike; the primer
  table writes the reverse primer as clamp + primer (old projects with the
  clamp at the end still load). 3'-clamped Tm values shift slightly.
- **Examples ▸ BRAF exon 15 CTCE assay (2005): V600E + D594G
  heteroduplexes** — the 127 bp fragment of Hinselwood, Abrahamsen & Ekstrøm
  2005 (identical to the existing BRAF example) with its 3' clamp, both
  pairs, Heteroduplexes ticked. The old examples' note cited PMID 15948220
  as Pichler; it is the CTCE paper.
- 2+-base substitutions (BRAF V600D/V600R) are warned as tandem mismatches
  (homoduplex order only), not as indels.
- Pair colours no longer include red (reserved for the dashed mutant).
- **Manual:** help section 7 "What the heteroduplex curves are, and their
  limitations", section 9 examples, README "Limitations" and "GC clamp
  orientation".

### What the data say (study on the NVMe disk)
`/run/media/per/NVMe Disk/limoncello-data/ctce/heteroduplex_model/`:
REPORT.md (sections 1-8), REPORT_kras2001.md (9), braf2005/REPORT.md.
Scripts run with the Limoncello `.venv`.

| data | order | spacing |
|---|---|---|
| 2007 BMC Genet, 27 fragments | G·T / A·G het first 27/27 | no model beats the layout 0/0.27/0.82/1 (LOO 0.41 min) |
| KRAS exon 1, 2001-02 archive, 279 traces, 12 mutants | G·N het first 12/12 (strand labels) | best fit = per-mismatch-type mean (LOO ~50 scans vs 7-scan error); context matters |
| BRAF exon 15, 2005, 4 mutants, 3' clamp | homoduplex order 4/4 (D594G mutant before WT); het identities not reported | homoduplex shifts linear in site ΔTm within the fragment (r 0.9999); hets later than that line; homoduplex gap 0.02-0.14 |
| rs1695, 42-nt clamp, Per's plates | G/G, A/A, G·T, A·C | plates 0/0.25-0.34/0.77-0.86/1; kras-fit 0/0.37/0.88/1; archive refit 0/0.27/0.75/1; NN 0/0.57/0.83/1 |

Conclusion: melting gives the order, not the distance. SantaLucia NN picks
up part of the sequence-context effect (r 0.6 within a mismatch class) but
predicts positions worse.

### Decisions waiting for Per
1. **New default mismatch values** from the 2001-02 archive refit (domain
   Tm): G·T 3.86, A·C 5.64, G·A 2.84, C·T 7.81, G·G 3.80, C·C 8.16 kcal/mol.
   Better or equal on 2007 (LOO 0.70 vs 0.81 min, site Tm), fits rs1695
   better, keeps every order; worse 2007 layout RMS with site Tm (0.18 vs
   0.11); best BRAF layout too. Changes the values Limoncello reads and the
   pinned numbers in `tests/test_hetmelt.py`. Not applied.
2. **A↔T SNPs** (A·A / T·T, e.g. BRAF V600E): no data; the two hets tie
   (placeholder 4.0). Runs with a known strand assignment would fix it.

### Next ideas
- A tandem-mismatch extension (V600D/V600R): the study's additive version
  (`braf2005/scripts/braf_model.py`) got the class order right; not in
  MeltScope.
- Ranking heteroduplexes of *different* mutations needs a whole-molecule
  measure (bases melted in a ~3 °C window around the run temperature), not
  site ΔTm; it ordered BRAF's 78 species pairs with 0.5-2 errors (kras-fit).
- Older audit items: hg19 allele choice in `dbsnp.resolve`, inPCR bounds,
  web Na+, Tm scale consistency, MAMA Δarea.
