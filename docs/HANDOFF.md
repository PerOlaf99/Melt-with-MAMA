# MeltScope handoff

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
