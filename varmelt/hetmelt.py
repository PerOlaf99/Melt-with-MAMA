"""Predicted CTCE peaks: homo- and heteroduplex melting of a SNP fragment.

A heterozygous sample (or a wildtype + mutant mix that is denatured and
re-annealed) gives four duplexes in CTCE: the two homoduplexes (wt/wt and
mut/mut) and the two heteroduplexes (wt top strand on mut bottom strand and
the reverse).  :func:`predict_peaks` predicts **which species each of the
four peaks is and in what order they elute**; it does *not* predict how
many minutes apart they are.

Model
-----
* Homoduplex melting is MeltScope's own (:mod:`varmelt.reference`,
  Blake-Delcourt / Blossey-Carlon stacks, Na+ 0.013 M by default), on the
  physical fragment: amplicon plus GC clamp.
* A heteroduplex has one mismatch at the variant base.  The two stacks that
  touch it are replaced by ``sqrt(s_wt * s_mut) * exp(-ddG / 2RT)``: the
  geometric mean of the two homoduplex stacks with a mismatch penalty
  ``ddG`` split over the two stacks.  ``ddG`` per mismatch type was fitted
  on the KRAS exon 1 CTCE data (Bjørheim et al. 2003; 24 heteroduplexes):
  G·A 2.61, G·T 3.21, G·G 3.53, A·C 3.75, C·T 4.25, C·C 4.68 kcal/mol.
  No data exist for A·A and T·T (A<->T SNPs); they use a placeholder
  (4.0) and the result carries a warning.
* Elution order: the most stable duplex runs first, so the species are
  sorted by their Tm at the variant base (``tm_site``) in descending order.
  ``tm_domain`` (mean Tm of the melting domain holding the variant) is
  reported too and breaks ties.
* Evidence: in the 27 fragments of Ekstrøm, Bjørheim & Thilly 2007 (BMC
  Genet 8:54) this puts the G·T (or A·G) heteroduplex first in 27/27, and
  the predicted het-het Tm gap correlates with the observed split
  (r ~ 0.4-0.5).  The homoduplex gap and the absolute spacing in minutes do
  **not** follow the calculated Tm across fragments (r ~ 0); the median
  observed pattern 0 / 0.27 / 0.82 / 1 (Homo1 -> last heteroduplex) is the
  better spacing prior (0 / 0.185 / 0.775 / 1 in the 2006 set).

Conventions
-----------
* ``pos`` is 1-based in the amplicon (the top strand, 5'->3', the strand of
  the forward primer, written without the GC clamp).
* A heteroduplex label ``X·Y`` names the top-strand base ``X`` paired with
  the bottom-strand base ``Y``.  For an A>G SNP the heteroduplexes are G·T
  (G-allele top strand on the A-allele bottom strand, whose base is T) and
  A·C.  The mismatch *type* is unordered (``mismatch``: "GT" for G·T or
  T·G).
* ``clamp_seq`` is written 5'->3' as it sits on its primer.  ``"5'"``: the
  clamp is on the forward primer and precedes the amplicon.  ``"3'"``: it is
  on the reverse primer, so the top strand ends with its reverse complement.
  ``None``/``"none"``: bare amplicon.

Returned dict (keys are stable; Limoncello reads them via
``python -m varmelt.peaks --json``)
-------------------------------------------------------------------------
``species``
    list in predicted elution order; each item: ``name`` ("Homo1",
    "Homo2", "Hetero1", "Hetero2"), ``kind`` ("homoduplex" /
    "heteroduplex"), ``label`` ("G/G" for a homoduplex, "G·T" for a
    heteroduplex; "wt/wt" and "mut/mut" for an indel), ``allele``
    (homoduplex allele, "-" = deleted, ``None`` for a heteroduplex),
    ``top``/``bottom`` (strand bases of a heteroduplex,
    ``None`` for a homoduplex), ``mismatch`` (unordered type, e.g. "GT"),
    ``ddg`` (kcal/mol used, ``None`` for homoduplexes), ``tm_site`` and
    ``tm_domain`` (deg C, 3 decimals).
``order``
    the labels joined in order, e.g. ``"G/G A/A G·T A·C"``.
``pattern_model``
    relative positions 0..1 from ``tm_site`` (linear two-state law); one
    per species.
``pattern_empirical``
    ``[0, 0.27, 0.82, 1]`` for an SNV (``None`` for an indel).
``variant``
    ``{"pos", "ref", "alt", "type"}``; ``pos`` 1-based in the amplicon,
    ``type`` "snv" or "indel".
``fragment``
    ``{"length", "clamp_side", "clamp_len", "variant_index"}`` (index
    0-based in the clamped fragment).
``flags``
    booleans ``lowest_domain``, ``placeholder_ddg``, ``indel``,
    ``homoduplex_tie``.
``warnings``
    list of human-readable strings (empty when nothing to flag).
``na``, ``measure`` ("site"), ``model`` (provenance string),
``model_version`` (int).

This module is pure Python (no primer3, no Qt).
"""
import functools
import math

from . import reference as R

#: MeltScope's 42-nt GC-clamp oligo (the same as ``primers.GC_CLAMP``,
#: repeated here so this module does not import primer3).
DEFAULT_CLAMP = "CGCCCGCCGCGCCCCGCGCCCGTCCCGCCGCCCCCGCCCGGG"

#: Mismatch penalty (kcal/mol) per unordered mismatch type, KRAS exon 1 fit
#: (Bjørheim 2003).  AA and TT: no data, placeholder.
DDG = {"AG": 2.61, "GT": 3.21, "GG": 3.53, "AC": 3.75, "CT": 4.25,
       "CC": 4.68, "AA": 4.0, "TT": 4.0}
PLACEHOLDER_DDG = frozenset({"AA", "TT"})

#: Median observed CTCE peak pattern, Homo1 -> last heteroduplex, 27
#: fragments (Ekstrøm, Bjørheim & Thilly 2007 BMC Genet 8:54).
EMPIRICAL_PATTERN = [0.0, 0.27, 0.82, 1.0]
EMPIRICAL_PATTERN_2006 = [0.0, 0.185, 0.775, 1.0]

MODEL_VERSION = 1
MODEL = ("varmelt hetmelt v1: Blake-Delcourt/Blossey-Carlon stacks "
         "(varmelt.reference); heteroduplex = geometric mean of the "
         "homoduplex stacks x exp(-ddG/2RT) on the two stacks next to the "
         "mismatch, ddG fitted on KRAS exon 1 CTCE (Bjorheim et al. 2003); "
         "elution order by Tm at the variant base; spacing prior from "
         "Ekstrom, Bjorheim & Thilly 2007 BMC Genet 8:54 (27 fragments)")

RCAL = 1.987          # cal/(mol K)
DOMAIN_TOL = 1.0      # deg C: bases within this of the site Tm form its domain
LOW_DOMAIN_TOL = 1.5  # deg C above the 10th percentile = "lowest domain"
TIE_TOL = 0.1         # deg C: homoduplexes closer than this may co-migrate

_COMP = str.maketrans("ACGT", "TGCA")


def _rc(seq: str) -> str:
    return seq.upper()[::-1].translate(_COMP)


def mismatch_type(top: str, bottom: str) -> str:
    """Unordered mismatch type of a top/bottom base pair, e.g. "GT"."""
    return "".join(sorted(top.upper() + bottom.upper()))


def norm_clamp_side(side):
    """``"5'"``, ``"3'"`` or ``None`` from 5/5'/3/3'/none/''."""
    if side is None:
        return None
    s = str(side).strip().lower().replace("'", "").replace("\u2032", "")
    if s in ("5", "fwd", "forward", "left"):
        return "5'"
    if s in ("3", "rev", "reverse", "right"):
        return "3'"
    if s in ("", "none", "no", "off", "-"):
        return None
    raise ValueError(f"clamp side must be 5, 3 or none, not {side!r}")


def _clean(seq: str, what: str) -> str:
    s = "".join(str(seq).split()).upper()
    if not s or any(ch not in "ACGT" for ch in s):
        raise ValueError(f"{what} must be DNA (A/C/G/T only)")
    return s


def attach_clamp(amplicon: str, clamp_seq: str, side):
    """``(fragment, offset)``: the clamped top strand and where the amplicon
    starts in it."""
    side = norm_clamp_side(side)
    clamp = (clamp_seq or "").upper()
    if side is None or not clamp:
        return amplicon, 0
    if side == "5'":
        return clamp + amplicon, len(clamp)
    return amplicon + _rc(clamp), 0


@functools.lru_cache(maxsize=512)
def _homo_profile(seq: str, na: float):
    return tuple(R.calc_tm_profile(seq, Na=na))


@functools.lru_cache(maxsize=512)
def _het_profile(seq_x: str, seq_y: str, v: int, ddg: float, na: float):
    """Per-base Tm of the X-top / Y-bottom heteroduplex, mismatch at 0-based
    *v*.  Only the two homoduplex stacks enter, so X/Y order is symmetric
    apart from *ddg*."""
    n = len(seq_x)
    kx = R._stack_keys(seq_x)
    ky = R._stack_keys(seq_y)
    sites = [k for k in (v + 1, v + 2) if 2 <= k <= n]   # stacks (v-1,v),(v,v+1)

    def weights(t_k):
        sx, _ = R._s_nn(kx, t_k, na)
        sy, _ = R._s_nn(ky, t_k, na)
        pen = math.exp(-1000.0 * ddg / (2.0 * RCAL * t_k))
        for k in sites:
            sx[k] = math.sqrt(sx[k] * sy[k]) * pen
        s_rl = [0.0] * (n + 2)
        for i in range(2, n + 1):
            s_rl[n + 2 - i] = sx[i]
        return sx, s_rl

    return tuple(R._scan_profile(n, weights))


def _domain(prof, v, tol=DOMAIN_TOL):
    """Contiguous bases around *v* whose Tm is within *tol* of ``prof[v]``."""
    lo = hi = v
    while lo - 1 >= 0 and abs(prof[lo - 1] - prof[v]) <= tol:
        lo -= 1
    while hi + 1 < len(prof) and abs(prof[hi + 1] - prof[v]) <= tol:
        hi += 1
    return lo, hi


def _mean(vals):
    vals = [x for x in vals if not math.isnan(x)]
    return sum(vals) / len(vals) if vals else float("nan")


def _r3(x):
    return None if x is None or math.isnan(x) else round(x, 3)


def _diff(wt: str, mut: str):
    """First differing index and the minimal ref/alt strings there."""
    n = min(len(wt), len(mut))
    i = next((k for k in range(n) if wt[k] != mut[k]), n)
    j = 0
    while (j < len(wt) - i and j < len(mut) - i
           and wt[len(wt) - 1 - j] == mut[len(mut) - 1 - j]):
        j += 1
    return i, wt[i:len(wt) - j] or "-", mut[i:len(mut) - j] or "-"


def predict_pair(wt: str, mut: str, clamp_seq: str = DEFAULT_CLAMP,
                 clamp_side="5'", na: float = 0.013) -> dict:
    """Predicted CTCE peaks for a wildtype/mutant amplicon pair (both
    5'->3', without clamp).  A same-length pair differing at one base is an
    SNV and gets all four species; anything else gets the homoduplex order
    only.  See the module docstring for the returned keys."""
    wt = _clean(wt, "wildtype amplicon")
    mut = _clean(mut, "mutant amplicon")
    if wt == mut:
        raise ValueError("wildtype and mutant are identical")
    side = norm_clamp_side(clamp_side)
    clamp = _clean(clamp_seq, "clamp sequence") if (side and clamp_seq) \
        else ""
    return _predict(wt, mut, clamp, side, float(na))


@functools.lru_cache(maxsize=256)
def _predict_cached(wt, mut, clamp, side, na):
    return _predict_uncached(wt, mut, clamp, side, na)


def _predict(wt, mut, clamp, side, na):
    import copy
    return copy.deepcopy(_predict_cached(wt, mut, clamp, side, na))


def _predict_uncached(wt, mut, clamp, side, na):
    i, ref, alt = _diff(wt, mut)
    snv = len(wt) == len(mut) and len(ref) == 1 and len(alt) == 1
    fx, off = attach_clamp(wt, clamp, side)
    fy, _ = attach_clamp(mut, clamp, side)
    side = side if clamp else None
    v = i + off
    px = _homo_profile(fx, na)
    py = _homo_profile(fy, na)
    warnings = []
    flags = {"lowest_domain": True, "placeholder_ddg": False,
             "indel": not snv, "homoduplex_tie": False}

    dom = _domain(px, v)

    def dom_mean(prof, d=dom):
        return _mean(prof[d[0]:d[1] + 1])

    # indel alleles can be long or empty ("-"): label them wt/mut
    lab_ref, lab_alt = (ref, alt) if snv else ("wt", "mut")
    species = [
        {"kind": "homoduplex", "allele": ref,
         "label": f"{lab_ref}/{lab_ref}",
         "top": None, "bottom": None, "mismatch": None, "ddg": None,
         "tm_site": px[v], "tm_domain": dom_mean(px)},
    ]
    if snv:
        species.append(
            {"kind": "homoduplex", "allele": alt, "label": f"{alt}/{alt}",
             "top": None, "bottom": None, "mismatch": None, "ddg": None,
             "tm_site": py[v], "tm_domain": dom_mean(py)})
        for top, other, s_top, s_bot in ((ref, alt, fx, fy),
                                         (alt, ref, fy, fx)):
            bottom = other.translate(_COMP)
            mm = mismatch_type(top, bottom)
            ddg = DDG[mm]
            ph = _het_profile(s_top, s_bot, v, ddg, na)
            species.append(
                {"kind": "heteroduplex", "allele": None,
                 "label": f"{top}\u00b7{bottom}", "top": top,
                 "bottom": bottom, "mismatch": mm, "ddg": ddg,
                 "tm_site": ph[v], "tm_domain": dom_mean(ph)})
            if mm in PLACEHOLDER_DDG:
                flags["placeholder_ddg"] = True
        if flags["placeholder_ddg"]:
            warnings.append(
                "A<->T SNV: no data for A\u00b7A / T\u00b7T mismatches "
                "(placeholder ddG 4.0 kcal/mol); the heteroduplex order is "
                "a guess")
    else:
        vy = min(v, len(py) - 1)
        species.append(
            {"kind": "homoduplex", "allele": alt,
             "label": f"{lab_alt}/{lab_alt}",
             "top": None, "bottom": None, "mismatch": None, "ddg": None,
             "tm_site": py[vy], "tm_domain": dom_mean(py, _domain(py, vy))})
        warnings.append(
            "indel or multi-base change: only the homoduplex order is "
            "predicted; heteroduplex (bulge) order is not modelled")

    if any(math.isnan(s["tm_site"]) for s in species):
        raise ValueError("the variant base does not melt inside the 40-120 "
                         "\u00b0C scan; no prediction possible")

    species.sort(key=lambda s: (-s["tm_site"], -(s["tm_domain"]
                                                 if not math.isnan(
                                                     s["tm_domain"])
                                                 else 0.0)))
    nh = ne = 0
    for s in species:
        if s["kind"] == "homoduplex":
            nh += 1
            s["name"] = f"Homo{nh}"
        else:
            ne += 1
            s["name"] = f"Hetero{ne}"

    homos = [s for s in species if s["kind"] == "homoduplex"]
    if abs(homos[0]["tm_site"] - homos[1]["tm_site"]) < TIE_TOL:
        flags["homoduplex_tie"] = True
        warnings.append(
            "the two homoduplexes differ by < 0.1 \u00b0C: they may "
            "co-migrate and their order is uncertain")

    amp_prof = [x for x in px[off:off + len(wt)] if not math.isnan(x)]
    if amp_prof:
        low = sorted(amp_prof)[len(amp_prof) // 10]
        if px[v] - low > LOW_DOMAIN_TOL:
            flags["lowest_domain"] = False
            warnings.append(
                f"variant is not in the lowest-melting domain (site Tm "
                f"{px[v]:.1f} \u00b0C vs lowest ~{low:.1f} \u00b0C); "
                "fragments like this fitted worst")

    t0 = species[0]["tm_site"]
    span = t0 - species[-1]["tm_site"]
    pattern = [round((t0 - s["tm_site"]) / span, 3) if span > 0 else 0.0
               for s in species]
    out_species = []
    for s in species:
        out_species.append({
            "name": s["name"], "kind": s["kind"], "label": s["label"],
            "allele": s["allele"], "top": s["top"], "bottom": s["bottom"],
            "mismatch": s["mismatch"], "ddg": s["ddg"],
            "tm_site": _r3(s["tm_site"]), "tm_domain": _r3(s["tm_domain"])})
    return {
        "species": out_species,
        "order": " ".join(s["label"] for s in out_species),
        "pattern_model": pattern,
        "pattern_empirical": list(EMPIRICAL_PATTERN) if snv else None,
        "variant": {"pos": i + 1, "ref": ref, "alt": alt,
                    "type": "snv" if snv else "indel"},
        "fragment": {"length": len(fx), "clamp_side": side,
                     "clamp_len": len(clamp) if side else 0,
                     "variant_index": v},
        "flags": flags,
        "warnings": warnings,
        "na": na,
        "measure": "site",
        "model": MODEL,
        "model_version": MODEL_VERSION,
    }


def predict_peaks(amplicon: str, pos: int, alt: str,
                  clamp_seq: str = DEFAULT_CLAMP, clamp_side="5'",
                  na: float = 0.013) -> dict:
    """Predicted CTCE peaks for the variant *alt* at 1-based *pos* of
    *amplicon* (top strand 5'->3', without clamp).

    *alt* replaces the single base at *pos*: one base = SNV (four species);
    ``"-"``/``""`` deletes it and a longer string replaces it (indel:
    homoduplex order only).  See the module docstring for conventions and
    the returned keys.
    """
    amp = _clean(amplicon, "amplicon")
    pos = int(pos)
    if not 1 <= pos <= len(amp):
        raise ValueError(f"pos {pos} is outside the amplicon (1..{len(amp)})")
    a = "".join(str(alt or "").split()).upper()
    if a == "-":
        a = ""
    if a and any(ch not in "ACGT" for ch in a):
        raise ValueError("alt must be A/C/G/T (or - for a deletion)")
    if a == amp[pos - 1]:
        raise ValueError(f"alt {a} equals the amplicon base at pos {pos}")
    mut = amp[:pos - 1] + a + amp[pos:]
    out = predict_pair(amp, mut, clamp_seq=clamp_seq, clamp_side=clamp_side,
                       na=na)
    out["variant"].update({"pos": pos, "ref": amp[pos - 1], "alt": a or "-"})
    return out


def summary_line(pred: dict) -> str:
    """One-line text: "1 G/G · 2 A/A · 3 G·T · 4 A·C"."""
    return " \u00b7 ".join(f"{k + 1} {s['label']}"
                            for k, s in enumerate(pred["species"]))


def format_table(pred: dict) -> str:
    """Short readable table for the CLI."""
    v = pred["variant"]
    fr = pred["fragment"]
    lines = [f"variant {v['ref']}>{v['alt']} at amplicon base {v['pos']} "
             f"({v['type']}); fragment {fr['length']} bp, clamp "
             f"{fr['clamp_side'] or 'none'}, Na {pred['na']} M",
             f"{'#':>2}  {'name':<8} {'label':<8} {'Tm site':>8} "
             f"{'Tm dom':>8} {'model':>6} {'typical':>7}"]
    emp = pred["pattern_empirical"] or []
    for k, s in enumerate(pred["species"]):
        e = f"{emp[k]:.2f}" if k < len(emp) else ""
        td = s["tm_domain"]
        td = f"{td:>8.2f}" if td is not None else f"{'n/a':>8}"
        lines.append(f"{k + 1:>2}  {s['name']:<8} {s['label']:<8} "
                     f"{s['tm_site']:>8.2f} {td} "
                     f"{pred['pattern_model'][k]:>6.2f} {e:>7}")
    lines.append("order from melting; spacing in minutes is not predicted "
                 "(typical 0 / 0.27 / 0.82 / 1)")
    for w in pred["warnings"]:
        lines.append("warning: " + w)
    return "\n".join(lines)
