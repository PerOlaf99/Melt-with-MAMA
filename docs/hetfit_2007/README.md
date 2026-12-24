# Heteroduplex mismatch values tested on the 2007 CTCE fragments (2026-12-24)

Data: Ekstrøm, Bjørheim & Thilly, *BMC Genetics* 2007, 8:54
(doi 10.1186/1471-2156-8-54; open access, PMC2042502).

| file | what |
|---|---|
| `fig56.json` | Figs 5–6: gaps (min) from peak 1 to peaks 2/3/4 per fragment, from the PDF's vector drawing (`pdftocairo -svg`; page 7: 0 min at x 187.01, 85.68 pt/min; page 8: 182.10, 90.02 pt/min). Fragment 27's square sits beside the legend: x 255.07 → 0.81 min (patched in the scripts). Runs: five 4-min cycles, 47–59 °C (#1–12) / 48–60 °C (#13–27). |
| `frags.tsv` | Table 1 rs numbers and primers (forward carries the clamp). #4 has no rs; #15 and #24 failed to predict. |
| `data.json` | Per fragment (24) and BRAF D594G/V600E (3' clamp), rs1695 (5' clamp): homoduplex site Tm and each heteroduplex's site Tm on a grid of evenly split penalties 0–12 kcal/mol, plus santalucia-nn stack terms. Built by `build.py` (needs `pred/<n>.json` from `python -m varmelt.peaks --rsid … --fwd … --rev … --clamp-side 5 --json`). |
| `fit.py` | Fits on the 24 fragments' gap ratios (2-1)/(4-1), (3-1)/(4-1) — in a wide sweep the gaps are linear in ΔTm (Ekstrøm, Warren & Thilly 2012). |
| `validate.py` | Recomputes ΔTm for BRCA1 (#1), BRAF D594G and rs1695 T9 under each model, refits the run model (BRAF + T9 times, BRCA1 17-temperature series) and reports the errors. |
| `params.json` | The fitted values. |

Fig. 4 (homoduplex gap after 7/12/17/20 one-minute cycles at 47–50 °C), from the vector drawing, seconds:
#2 11.5/26.4/44.7/64.1, #9 9.8/27.5/41.2/55.4, #10 11.4/24.6/46.3/62.8, #12 14.2/36.0/65.1/98.3.

## Result

| mismatch values | 24-fragment ratio rms | leave-one-out | BRAF+T9 rms (worst) | BRCA1 series rms |
|---|---|---|---|---|
| kras-fit (default) G·T 3.21, A·C 3.75, A·G 2.61, C·T 4.25 | 0.112 | — | 0.12 (0.17) min | 23 s |
| refit on these 24: G·T 3.02, A·C 3.83, A·G 2.75, C·T 3.48 | 0.098 | 0.112 | 0.16 (0.35) | 22 s |
| archive refit (2001-02): G·T 3.86, A·C 5.64, A·G 2.84, C·T 7.81 | 0.175 | — | 0.28 (0.54) | 22 s |
| santalucia-nn (context) | 0.180 | — | 0.47 (0.98) | 39 s |
| hybrid a·NN + b per type (a = 0.07) | 0.097 | 0.121 | 0.16 (0.35) | 22 s |

The default stays: nothing beats it out of sample, and the independent BRAF/T9/BRCA1 data
favour it. Heteroduplex order is right in 24/24 for all. No model follows which fragments
have a wide or a narrow heteroduplex gap (r ≈ 0): the fragment-to-fragment variation is not
mismatch type and not nearest-neighbour context at the site. The archive values (from KRAS
traces) and NN both do worse here, so the pending "archive refit" decision should be no.

## Next step (the research question)

BRCA1's first heteroduplex (G·T) separates too early in every model (43.5 °C: model ~40 s,
measured 17 s), so its effective destabilisation is smaller than computed. Ideas to test on
this dataset: a whole-domain measure (bases melted in a window around the run temperature,
or the domain mean Tm) instead of the Tm at the variant base; the variant's distance from
the domain boundary; loop entropy of the mismatch inside a melted domain.

## Whole-domain and window measures (2026-12-24, second pass)

`domain.py` scans every species (two homoduplexes; each heteroduplex at mismatch penalties
0–6 kcal/mol in 0.5 steps and with santalucia-nn) for the open probability of every base,
54–88 °C in 0.2 °C steps (cache: `HETFIT_CACHE`, ~5 min on 4 cores), and writes
`data_<measure>.json`. `fit.py` / `validate.py` take `HETFIT_DATA=data_<measure>.json`
and `HETFIT_PARAMS=<out>.json`. Measures (temperature where …):
`site` the variant base is half open (= data.json; check: kras rms 0.113 vs 0.112);
`domN` N % of the wild type's domain (bases within 1 °C of the site Tm) is open;
`openhalf` half the domain's length of bases is open anywhere; `winW` the mean of bases
site ± W is half open.

| measure | kras-fit ratio rms | refit leave-one-out | BRAF+T9 rms (worst), kras | BRCA1 rms, kras | fitted R |
|---|---|---|---|---|---|
| site (current) | 0.113 | 0.114 | 0.11 (0.17) min | 23 s | 0.25 |
| win7 | 0.107 | 0.104 | 0.12 (0.19) | 22 s | 0.29 |
| win15 | 0.105 | 0.101 | 0.13 (0.22) | 21 s | 0.31 |
| dom20 | 0.110 | 0.106 | 0.15 (0.23) | 20 s | 0.32 |
| dom50 (whole domain) | 0.164 | 0.160 | 0.15 (0.26) | 39 s | 0.59 |
| dom80 | 0.228 | 0.221 | — | — | — |
| openhalf | 0.176 | 0.163 | 0.81 (1.28) | 30 s | 0.35 |

- The whole domain (dom50, openhalf, dom80) is clearly worse: a mismatch does not shift the
  whole domain's melting; it opens its neighbourhood first.
- A local window of ±7–15 bases is slightly better on the 24 fragments (about 8–11 %), about
  equal on BRAF/T9/BRCA1, and brings the fitted mobility ratio R (0.29–0.32) into the range
  the theory paper measured (vm/va 0.65–0.69, R 0.31–0.35); the site measure needs 0.25.
  Small gain on n = 24: a candidate, not adopted.
- BRCA1's early separation at 43.5 °C (model ~41–44 s against 17 s measured, and the mutant
  homoduplex 10 s against 2 s) is unchanged by every measure, so it is not the Tm measure;
  look at the run model (cycling average, chamber lag at the low set point) instead.

`features.py`: kras-fit residuals vs sequence features (Pearson r, n = 24). Fragment length,
distance from clamp or far end, GC of the ±1, ±2–3 and ±4–10 neighbours: all |r| ≤ 0.27.
Domain length (r −0.48 with the first-heteroduplex residual) and the Tm step to the next
domain (r −0.50 with the measured heteroduplex spread) stand out. Mismatch pair: 22 of 24
are transitions (G·T/A·C), 2 transversions (C·T/A·G), so the A·G and C·T values rest on two
fragments.
