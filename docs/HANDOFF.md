# MeltScope handoff

## 2026-12-24 (home): data-backed CE run model — start here

All committed and pushed (main). What changed since the 12-23 section below
(details further down in it):
- **Simulated CE** (`varmelt/cesim.py`, `gui/cesim_dialog.py`): three
  alleles; follows the pair drawn in the chart; single-strand peak a broad
  Gaussian; injection normal/double, detection 0.3 %, practical-limit note;
  primer peak at 0.81 × T0 (measured: Ekstrøm, Warren & Thilly 2012 Fig. 2).
- **Run model refitted** on BRAF 2005 + rs1695 T9 + the BRCA1 series at 17
  temperatures (Ekstrøm, Bjørheim & Thilly 2007 Fig. 3B): R 0.251, W 1.47;
  new preset `run_brca1`; **Cycling ±** control (0–6 °C), checked without
  refitting against BRCA1 run with 47–50 vs 47–59 °C cycles (gap ratio
  0.46–0.55 model, 0.50–0.56 measured). Notes in the window: hot runs (the
  measured gaps plateau at ~1/3), heteroduplex-gap spread (0.8–2×).
- **Heteroduplex gap ×** control (0.8–2.5, run models only): spreads the
  two heteroduplexes apart in Tm around their mean (`het_gap` in
  `simulate`, `HET_GAP_RANGE`; peaks keep `dtm`, drawn from `dtm_run`).
  Preset `run_brca1` starts at ×2.4 (its gap in the 2007 wide sweep was 2.4×
  the computed one): the least stable heteroduplex then leaves the main peak
  first, the other after it, then the mutant homoduplex, as measured (BRCA1
  series rms 23 → 18 s; 43.5 °C 10/35/63 s vs 2/17/44 measured). BRAF/T9 ×1
  (24 fragments: 0.82–2.0×, median 1.12). An asymmetric melting transition
  was tried too (R 0.33, BRCA1 14 s, BRAF+T9 0.13 vs 0.12 min): not adopted.
- Peak labels in the CE chart sit above the trace under their whole width
  (no longer covering a neighbouring peak), stacked when they would overlap.
- The simulation states it is an approximation, with the papers behind it:
  banner in the window (`cesim.APPROXIMATION_NOTE`), a line on the chart
  (so saved images carry it), the window title, and the manual.
- **Mismatch values** tested on the 27-fragment data: kras-fit stays (see
  `docs/hetfit_2007/README.md`); recommend NOT applying the archive refit.
- Papers used (in `~/Nedlastinger` on the home PC): `Braf_CTCE.pdf`,
  `Kras_CTCE.pdf`, `1471-2156-8-54.pdf` (2007, 27 fragments),
  `Theory_CTCE.pdf` (2012, separation principles).

**Open / next**
1. BRCA1's G·T heteroduplex separates too early in every model (43.5 °C:
   ~40 s vs 17 s measured). Tested (second pass, `domain.py`): the whole
   domain as measure is clearly worse; a ±7–15-base window around the variant
   is ~10 % better on the 24 fragments, equal on BRAF/T9/BRCA1 and gives R
   0.31 (theory paper 0.31–0.35) — a candidate, not adopted. No measure fixes
   BRCA1's early separation, so look at the run model (cycling average,
   chamber lag) next. Residuals follow domain length and the Tm step to the
   next domain, not fragment length or ±1–10 neighbour GC (`features.py`;
   `docs/hetfit_2007/README.md`).
2. Hot runs: the measured plateau (gaps stay at ~1/3 of max well above
   Tm) is not modelled.
3. Number of cycles (Fig. 4: gaps grow faster than linearly) — no control.
4. BRAF V600E A·A / T·T: still the 4.0 placeholder, both hets at one time.
5. Absolute gaps per fragment in a wide sweep are not predictable from the
   site Tm (real gaps are much more even than the model's).

## 2026-12-23 (home): Simulated CE window, boxed Heteroduplexes tick — where to pick up

Branch `main`, all pushed (`fb07632` .. `ac007d3`). The home PC pushes
with its own MeltScope deploy key (`~/.ssh/id_ed25519_meltscope`, host
alias `github-meltscope` in `~/.ssh/config`, read/write on this repo only).
Tests: 191 pass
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

- **Three-allele simulated CE** (later on 12-23): `hetmelt.predict_three`
  (wild type + two single-base variants, at two bases or the same base;
  nine species; mut×mut heteroduplexes carry both mismatches via
  `_het_profile_multi`; each species placed by its largest Tm change from
  the wild type over the variant bases, `dtm` / `site`; neighbouring bases
  refused; co-migration < 0.1 °C and different-domain warnings).
  `cesim.simulate(..., fractions=(wt, m1, m2))`, mass action f_i·f_j, nine
  peaks add up to 40; typical layout not offered. Window: "3 alleles…"
  button / Design ▸ Simulated CE of three alleles… (Ctrl+Shift+E), second
  variant from another pair with the same wild type or typed ("48 C"); a
  slider per variant, wild type the rest; presets ⅓ each … 98/1/1; table
  with Alleles (top / bottom) and Site. Tests `tests/test_cesim3.py`.
- **Simulated CE takes the pair drawn in the chart**, not just the
  highlighted row (Per hit this: D594G drawn, V600E highlighted, window
  showed V600E). One pair drawn → that; several → highlighted if drawn,
  else asks; none → highlighted. Header names the variant (base, change).
- **Single-strand peak** now a broader symmetric Gaussian (sigma 5 scans,
  chosen, not measured; no Taq satellites): ssDNA is not shaped by
  melting/re-annealing; its arrival spreads evenly (Per).
- **Injection and primer peak** (Per, from the BRAF paper): Injection
  Normal (10 kV 15 s) / Double (30 s) = ×2 signal on the same noise;
  default detection limit now 0.3 % (paper LODs 0.31 / 0.26 / 0.1 %;
  V600R hets at 0.24 % only with double injection); note below 0.1 % allele
  share (Taq errors, sampling). Primer peak: free 6-FAM clamp oligo, fixed
  time per run (0.80 × T0, CHOSEN: the paper gives no time; T9 traces
  aligned on Homo1, raw scan or the standard show no consistent early
  peak — maybe the primer was used up; then free FAM or a labelled
  primer-dimer may show instead), Gaussian sigma 2 scans, height 20. KRAS
  (two primers: labelled 60-mer with clamp + 20-mer reverse) has a
  different labelled primer. Check against a real run with primer left in.
- **Open: BRAF V600E heteroduplexes (A·A / T·T) merge** in the simulation:
  kras-fit has no A·A/T·T data, both get placeholder 4.0 → identical
  curves; the 2005 paper resolves them (E 34.0 / F 34.4 min, which is which
  not stated). santalucia-nn for A·A/T·T would give 35.85 / 35.94 (0.09
  apart); fitting them on E/F needs 1.38 / 1.62 kcal/mol, far below all
  measured values (2.61–4.68), likely absorbing model error (V600E is
  outside the lowest domain). Waiting for Per's decision.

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
- **Refitted with a temperature series** (later on 12-23, Per's question
  whether the slider is guessing): Ekstrøm, Bjørheim & Thilly 2007 (BMC
  Genet 8:54, PDF `~/Nedlastinger/1471-2156-8-54.pdf`) Fig. 3B: BRCA1 #1
  rs799923 T>C, 17 mean temps 41.5–57.5 °C (cycles ±1.5), seconds from
  peak 1 to 2/3/4 READ OFF THE FIGURE (±5 s), in `cesim.BRCA1_SERIES`.
  Fig. 3A is the 48.5 °C run (text; its gaps 78/210/276 s match 3B — the
  caption's "47–59 °C" is wrong). Joint fit, BRCA1 up to 51.5 °C, cycling
  averaged: R 0.251, W 1.47 (was 0.263 / 1.57: the series confirms the
  shape); BRAF T0 31.645 s −3.707; T9 T0 21.917 s −2.912 (rms 0.12, worst
  0.17); BRCA1 T0 24.809, wt site Tm 49.775 on the programmed scale (paper:
  70.7 − 21 = 49.7 in urea), rms 23 s. New preset `run_brca1` (48.5 °C,
  amp 1.5). Misfits kept as notes: homoduplex gap 116 s vs 85 measured,
  4−1 255 vs 285 (dTm ratio from hetmelt, not the T response); above
  s = +2.7 (52.5 °C) the measured gaps plateau at ~1/3 of max, the model
  closes them — `cesim.run_beyond_data` adds a note in the window. Tried a
  free-dTm fit: −1.0 / −2.5 / −3.5 (vs −1.5 / −3.2 / −3.6) gives rms 14 s,
  not adopted. The paper has 26 more fragments, but only at one
  temperature each (Figs 5–6).
- **27 fragments, Fig. 4 and the theory paper** (12-24). Figs 4–6 marker
  positions taken from the PDF's vector drawing (pdftocairo -svg; page 7
  0 min at x 187.01, 85.68 pt/min; page 8 182.10, 90.02 pt/min; Fig. 4
  y 0 at 231.66, 1.1512 pt/s). MeltScope predictions for 24 fragments
  (Table 1 primers, 5' clamp; #4 has no rs, #15/#24 failed). Findings:
  (1) Wide-sweep absolute gaps are even across fragments (4-1 1.5–3.2 min)
  but the model's vary 0.15–5.3: per-fragment Tm placement in the sweep is
  not predictable (low-Tm #12/#25/#27 separate well in reality); a global
  refit with a broad tail component did not help (rms ~1 min), not
  adopted. (2) Gap ratios: no general bias in the computed dTm — het gap
  0.82–2.0× computed (IQR, median 1.12; single-domain 0.86), so no
  correction; the window states the spread (`cesim.HET_GAP_SPREAD`). An
  earlier homoduplex ×0.70 / het ×0.86 fit was an artefact of the model
  saturating at the sweep edges (theory: a sweep covering all Tm gives
  gaps linear in dTm). (3) Cycling: theory paper (Ekstrøm, Warren &
  Thilly, Electrophoresis 2012, 33:1162; `~/Nedlastinger/Theory_CTCE.pdf`):
  two-state, fast kinetics, gap = Δv × time between the Tm values ×
  cycles; vm/va 0.65–0.69 (R 0.31–0.35); ramps 0.14 up / 0.061 down °C/s;
  cycles take 23.5 min for 20 programmed; chamber doesn't reach the low
  set point; no band broadening. New `cycle_amp` (run_time amp, dialog
  "Cycling ±", 0–6 °C, defaults to the preset's). Check without refitting:
  BRCA1 wide (47–59) vs focused (47–50) gaps 0.46–0.55 model vs 0.50–0.56
  measured (test). Fig. 4 (homo gap vs 7/12/17/20 cycles, #2/9/10/12)
  grows faster than linearly — not modelled (no cycles control yet).
  (4) Primer: 2012 Fig. 2, primer ~17 min vs annealed fragments ~21 min →
  `PRIMER_POS` 0.81 × T0 (was 0.80 chosen). Open: BRCA1's own hets are
  further apart than computed (onset 4-1 before 3-1 at 43.5 °C), BRAF V600E
  A·A/T·T still placeholder.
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

### Mismatch values tested on the 2007 fragments (12-24)
`docs/hetfit_2007/` (data, scripts, README): kras-fit, a refit on the 24
fragments, the archive refit, santalucia-nn and a hybrid, fitted on the gap
ratios and validated on BRCA1 / BRAF / T9. **kras-fit stays** (out of
sample no better model; independent data favour it); archive and NN are
worse. Per-fragment heteroduplex-gap variation is not explained by mismatch
type or NN context (r ≈ 0). Next: a whole-domain measure instead of the
site Tm (see the README).

### Decisions waiting for Per
1. **New default mismatch values** from the 2001-02 archive refit (domain
   Tm) — 12-24: worse on the 2007 fragments and on BRAF/T9 than kras-fit,
   recommend not applying: G·T 3.86, A·C 5.64, G·A 2.84, C·T 7.81, G·G 3.80, C·C 8.16 kcal/mol.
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
