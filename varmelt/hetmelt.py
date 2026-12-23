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
  (4.0) and the result carries a warning.  This is the default parameter
  set, ``mismatch_params="kras-fit"``.
* ``mismatch_params="santalucia-nn"`` (option; CLI ``--mismatch-params``)
  instead penalises each of the two stacks by its own published
  nearest-neighbour value, ``ddH - T*ddS`` with ``ddH = dH(mismatch stack)
  - (dH(WC stack, allele X) + dH(WC stack, allele Y))/2`` (same for dS),
  evaluated at every scan temperature: SantaLucia-lab 1 M NaCl tables
  (Allawi & SantaLucia 1997-98, Peyret et al. 1999, SantaLucia & Hicks
  2004; as bundled with primer3).  The salt correction is the same per
  phosphate for both, so it cancels in the difference.  It is context-
  dependent and covers A·A / T·T, but on the CTCE data it predicted the
  peak spacing no better than kras-fit (heteroduplex_model REPORT.md
  section 8), so it is not the default.  ``ddg`` is then reported as the
  sum over the two stacks at 37 deg C.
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
``na``, ``measure`` ("site"), ``mismatch_params`` ("kras-fit" or
"santalucia-nn"), ``model`` (provenance string),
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

#: Mismatch parameter sets for the heteroduplex stacks (``mismatch_params``).
#: ``"kras-fit"``: one ddG per mismatch type (:data:`DDG`), split evenly
#: over the two stacks beside the mismatch.  ``"santalucia-nn"``: the
#: published nearest-neighbour stacks of the SantaLucia lab (see
#: :data:`NN_WC` / :data:`NN_MM`), context-dependent per stack.
MISMATCH_PARAMS = ("kras-fit", "santalucia-nn")
DEFAULT_MISMATCH_PARAMS = "kras-fit"

# Nearest-neighbour stacks at 1 M NaCl, "5'XY3'/3'ZW5'" then dH (kcal/mol)
# and dS (cal/(K mol)): 16 Watson-Crick stacks (SantaLucia & Hicks 2004)
# and the 96 stacks holding one internal mismatch next to a Watson-Crick
# pair (G.T Allawi & SantaLucia 1997; G.A, C.T, A.C Allawi & SantaLucia
# 1998; A.A, C.C, G.G, T.T Peyret et al. 1999).  Copied from primer3's
# primer3_config/stack.dh|ds and stackmm.dh|ds (the tables primer3 itself
# uses) so this module needs no primer3 at run time.
_NN_TABLE = """
    AA/TT -7.9 -22.2  AC/TG -8.4 -22.4  AG/TC -7.8 -21  AT/TA -7.2 -20.4
    CA/GT -8.5 -22.7  CC/GG -8 -19.9  CG/GC -10.6 -27.2  CT/GA -7.8 -21
    GA/CT -8.2 -22.2  GC/CG -9.8 -24.4  GG/CC -8 -19.9  GT/CA -8.4 -22.4
    TA/AT -7.2 -21.3  TC/AG -8.2 -22.2  TG/AC -8.5 -22.7  TT/AA -7.9 -22.2
    AA/AT 4.7 12.9  AA/CT 7.6 20.2  AA/GT 3 7.4  AA/TA 1.2 1.7
    AA/TC 2.3 4.6  AA/TG -0.6 -2.3  AC/AG -2.9 -9.8  AC/CG -0.7 -3.8
    AC/GG 0.5 3.2  AC/TA 5.3 14.6  AC/TC 0 -4.4  AC/TT 0.7 0.2
    AG/AC -0.9 -4.2  AG/CC 0.6 -0.6  AG/GC -4 -13.2  AG/TA -0.7 -2.3
    AG/TG -3.1 -9.5  AG/TT 1 0.9  AT/AA 1.2 1.7  AT/CA 5.3 14.6
    AT/GA -0.7 -2.3  AT/TC -1.2 -6.2  AT/TG -2.5 -8.3  AT/TT -2.7 -10.8
    CA/AT 3.4 8  CA/CT 6.1 16.4  CA/GA -0.9 -4.2  CA/GC 1.9 3.7
    CA/GG -0.7 -2.3  CA/TT 1 0.7  CC/AG 5.2 14.2  CC/CG 3.6 8.9
    CC/GA 0.6 -0.6  CC/GC -1.5 -7.2  CC/GT -0.8 -4.5  CC/TG 5.2 13.5
    CG/AC 1.9 3.7  CG/CC -1.5 -7.2  CG/GA -4 -13.2  CG/GG -4.9 -15.3
    CG/GT -4.1 -11.7  CG/TC -1.5 -6.1  CT/AA 2.3 4.6  CT/CA 0 -4.4
    CT/GC -1.5 -6.1  CT/GG -2.8 -8  CT/GT -5 -15.8  CT/TA -1.2 -6.2
    GA/AT 0.7 0.7  GA/CA -2.9 -9.8  GA/CC 5.2 14.2  GA/CG -0.6 -1
    GA/GT 1.6 3.6  GA/TT -1.3 -5.3  GC/AG -0.6 -1  GC/CA -0.7 -3.8
    GC/CC 3.6 8.9  GC/CT 2.3 5.4  GC/GG -6 -15.8  GC/TG -4.4 -12.3
    GG/AC -0.7 -2.3  GG/CA 0.5 3.2  GG/CG -6 -15.8  GG/CT 3.3 10.4
    GG/GC -4.9 -15.3  GG/TC -2.8 -8  GT/AA -0.6 -2.3  GT/CC 5.2 13.5
    GT/CG -4.4 -12.3  GT/CT -2.2 -8.4  GT/GA -3.1 -9.5  GT/TA -2.5 -8.3
    TA/AA 4.7 12.9  TA/AC 3.4 8  TA/AG 0.7 0.7  TA/CT 1.2 0.7
    TA/GT -0.1 -1.7  TA/TT 0.2 -1.5  TC/AA 7.6 20.2  TC/AC 6.1 16.4
    TC/AT 1.2 0.7  TC/CG 2.3 5.4  TC/GG 3.3 10.4  TC/TG -2.2 -8.4
    TG/AA 3 7.4  TG/AG 1.6 3.6  TG/AT -0.1 -1.7  TG/CC -0.8 -4.5
    TG/GC -4.1 -11.7  TG/TC -5 -15.8  TT/AC 1 0.7  TT/AG -1.3 -5.3
    TT/AT 0.2 -1.5  TT/CA 0.7 0.2  TT/GA 1 0.9  TT/TA -2.7 -10.8
"""


def _parse_nn(text):
    vals = text.split()
    tab = {vals[i]: (float(vals[i + 1]), float(vals[i + 2]))
           for i in range(0, len(vals), 3)}
    wc = {k: v for k, v in tab.items()
          if k[3] == k[0].translate(_COMP) and k[4] == k[1].translate(_COMP)}
    mm = {k: v for k, v in tab.items() if k not in wc}
    return wc, mm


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
MODEL_NN = ("varmelt hetmelt v1: Blake-Delcourt/Blossey-Carlon stacks "
            "(varmelt.reference); heteroduplex = geometric mean of the "
            "homoduplex stacks, each stack next to the mismatch penalised "
            "by ddH - T ddS = NN(mismatch stack) - mean NN(Watson-Crick "
            "stacks) from the SantaLucia-lab tables (Allawi & SantaLucia "
            "1997-98, Peyret et al. 1999, SantaLucia & Hicks 2004; 1 M "
            "NaCl, via primer3's tables); elution order by Tm at the "
            "variant base")

RCAL = 1.987          # cal/(mol K)
DOMAIN_TOL = 1.0      # deg C: bases within this of the site Tm form its domain
LOW_DOMAIN_TOL = 1.5  # deg C above the 10th percentile = "lowest domain"
TIE_TOL = 0.1         # deg C: homoduplexes closer than this may co-migrate

_COMP = str.maketrans("ACGT", "TGCA")

#: Watson-Crick / single-mismatch NN stacks, ``{"XY/ZW": (dH, dS)}``.
NN_WC, NN_MM = _parse_nn(_NN_TABLE)
T_NN_REF = 310.15     # K: the reported santalucia-nn ddG is at 37 deg C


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


def _stack_terms(ddg):
    """Per-stack mismatch terms ``((ddH, ddS), (ddH, ddS))`` (kcal/mol,
    cal/(K mol)) for the stacks left and right of the mismatch.  A plain
    number is the kras-fit penalty, split evenly and temperature-free."""
    if isinstance(ddg, (int, float)):
        half = (float(ddg) / 2.0, 0.0)
        return (half, half)
    return tuple((float(h), float(s)) for h, s in ddg)


def nn_stack_terms(seq_x: str, seq_y: str, v: int):
    """santalucia-nn mismatch terms of the X-top / Y-bottom heteroduplex
    (mismatch at 0-based *v*): for the stack left and right of it,
    ``ddH = dH(mismatch stack) - (dH(WC stack of X) + dH(WC stack of Y))/2``
    and the same for dS, from :data:`NN_MM` / :data:`NN_WC`.  The mean of
    the two Watson-Crick stacks is subtracted because hetmelt starts from
    the geometric mean of the two homoduplex stacks; a missing neighbour
    (mismatch at a fragment end) gives ``(0, 0)``."""
    x, y = seq_x[v], seq_y[v]
    b = y.translate(_COMP)                 # bottom-strand base opposite x
    out = []
    if v >= 1:
        lft = seq_x[v - 1]
        lc = lft.translate(_COMP)
        mm = NN_MM[f"{lft}{x}/{lc}{b}"]
        wx = NN_WC[f"{lft}{x}/{lc}{x.translate(_COMP)}"]
        wy = NN_WC[f"{lft}{y}/{lc}{b}"]
        out.append((mm[0] - (wx[0] + wy[0]) / 2.0,
                    mm[1] - (wx[1] + wy[1]) / 2.0))
    else:
        out.append((0.0, 0.0))
    if v + 1 < len(seq_x):
        rgt = seq_x[v + 1]
        rc_ = rgt.translate(_COMP)
        mm = NN_MM[f"{x}{rgt}/{b}{rc_}"]
        wx = NN_WC[f"{x}{rgt}/{x.translate(_COMP)}{rc_}"]
        wy = NN_WC[f"{y}{rgt}/{b}{rc_}"]
        out.append((mm[0] - (wx[0] + wy[0]) / 2.0,
                    mm[1] - (wx[1] + wy[1]) / 2.0))
    else:
        out.append((0.0, 0.0))
    return tuple(out)


def stack_ddg(terms, t_k: float = T_NN_REF) -> float:
    """Total mismatch penalty (kcal/mol) of per-stack *terms* at *t_k*."""
    return sum(h - t_k * s / 1000.0 for h, s in _stack_terms(terms))


def _mismatch_terms(seq_x, seq_y, v, mm, params):
    """``(terms, reported ddG)`` for one heteroduplex."""
    if params == "santalucia-nn":
        terms = nn_stack_terms(seq_x, seq_y, v)
        return terms, round(stack_ddg(terms), 3)
    if params != "kras-fit":
        raise ValueError(f"mismatch_params must be one of "
                         f"{', '.join(MISMATCH_PARAMS)}, not {params!r}")
    return DDG[mm], DDG[mm]


@functools.lru_cache(maxsize=512)
def _het_profile(seq_x: str, seq_y: str, v: int, ddg, na: float):
    """Per-base Tm of the X-top / Y-bottom heteroduplex, mismatch at 0-based
    *v*.  *ddg* is a number (kras-fit: split evenly over the two stacks) or
    per-stack ``((ddH, ddS), (ddH, ddS))`` terms (santalucia-nn), which add
    ``ddH - T*ddS`` to the free energy of the stack left / right of the
    mismatch at every scan temperature T."""
    n = len(seq_x)
    kx = R._stack_keys(seq_x)
    ky = R._stack_keys(seq_y)
    terms = _stack_terms(ddg)
    sites = [(k, t) for k, t in zip((v + 1, v + 2), terms)
             if 2 <= k <= n]                 # stacks (v-1,v),(v,v+1)

    def weights(t_k):
        sx, _ = R._s_nn(kx, t_k, na)
        sy, _ = R._s_nn(ky, t_k, na)
        for k, (dh, ds) in sites:
            pen = math.exp(-1000.0 * (dh - t_k * ds / 1000.0)
                           / (RCAL * t_k))
            sx[k] = math.sqrt(sx[k] * sy[k]) * pen
        s_rl = [0.0] * (n + 2)
        for i in range(2, n + 1):
            s_rl[n + 2 - i] = sx[i]
        return sx, s_rl

    return tuple(R._scan_profile(n, weights))


@functools.lru_cache(maxsize=128)
def _het_pair_profiles(frag_x, frag_y, v, na, params):
    out = []
    for top, oth in ((frag_x, frag_y), (frag_y, frag_x)):
        t, b = top[v], oth[v].translate(_COMP)
        mm = mismatch_type(t, b)
        terms, ddg = _mismatch_terms(top, oth, v, mm, params)
        out.append({"label": f"{t}\u00b7{b}", "top": t, "bottom": b,
                    "mismatch": mm, "ddg": ddg,
                    "profile": _het_profile(top, oth, v, terms, na)})
    return tuple(out)


def heteroduplex_profiles(frag_x: str, frag_y: str, na: float = 0.013,
                          mismatch_params: str = DEFAULT_MISMATCH_PARAMS):
    """Per-base melting maps of the two heteroduplexes of a clamped SNV
    fragment pair (same length, one differing base), for plotting next to
    the homoduplex maps.  Returns two dicts ``label`` ("G\u00b7T": top base
    of *frag_x* first), ``top``, ``bottom``, ``mismatch``, ``ddg`` and
    ``profile`` (tuple of deg C, one per fragment base); ``[]`` for an
    indel or identical sequences.  Memoised per (fragments, Na, params)."""
    fx, fy = frag_x.upper(), frag_y.upper()
    if len(fx) != len(fy):
        return []
    diff = [k for k in range(len(fx)) if fx[k] != fy[k]]
    if len(diff) != 1:
        return []
    return [dict(d) for d in _het_pair_profiles(fx, fy, diff[0], float(na),
                                                mismatch_params)]


@functools.lru_cache(maxsize=512)
def _het_profile_multi(seq_x: str, seq_y: str, sites, na: float):
    """Per-base Tm of the X-top / Y-bottom duplex with one or more mismatches:
    *sites* is a tuple of ``(v, terms)`` (0-based mismatch base, the terms
    of :func:`_het_profile`).  Each mismatch penalises the stacks left and
    right of it, on the geometric mean of the two homoduplex stacks; with
    one site this is :func:`_het_profile`."""
    n = len(seq_x)
    kx = R._stack_keys(seq_x)
    ky = R._stack_keys(seq_y)
    pen_sites = []
    for v, ddg in sites:
        for k, t in zip((v + 1, v + 2), _stack_terms(ddg)):
            if 2 <= k <= n:
                pen_sites.append((k, t))
    stacks = sorted({k for k, _ in pen_sites})

    def weights(t_k):
        sx, _ = R._s_nn(kx, t_k, na)
        sy, _ = R._s_nn(ky, t_k, na)
        for k in stacks:
            w = math.sqrt(sx[k] * sy[k])
            for kk, (dh, ds) in pen_sites:
                if kk == k:
                    w *= math.exp(-1000.0 * (dh - t_k * ds / 1000.0)
                                  / (RCAL * t_k))
            sx[k] = w
        s_rl = [0.0] * (n + 2)
        for i in range(2, n + 1):
            s_rl[n + 2 - i] = sx[i]
        return sx, s_rl

    return tuple(R._scan_profile(n, weights))


def predict_three(wt: str, mut1: str, mut2: str,
                  clamp_seq: str = DEFAULT_CLAMP, clamp_side="5'",
                  na: float = 0.013,
                  mismatch_params: str = DEFAULT_MISMATCH_PARAMS,
                  names=("wt", "mut1", "mut2")) -> dict:
    """Predicted CTCE peaks of a sample with three alleles of one fragment:
    the wildtype and two single-base variants (amplicons 5'->3' without
    clamp, same length).  The variants may sit at two bases (e.g. BRAF V600E
    and D594G: the mut1/mut2 heteroduplexes then carry two mismatches) or at
    the same base (a tri-allelic SNV).

    Nine species: three homoduplexes and, for each pair of alleles, the two
    heteroduplexes (either allele on top).  Each species' stability is its
    Tm difference from the wildtype homoduplex at the variant base where
    that difference is largest (``dtm``; ``tm_site`` and ``site`` say which
    base): a duplex is slowed by the weakest place it opens, and a variant
    that stabilises its own base hardly moves the other.  Species are named
    Homo1-3 and Hetero1-6 in order of stability (first eluting first).

    Returns the keys of :func:`predict_pair` (``pattern_empirical`` None,
    ``variant`` for mut1) plus ``n_alleles`` 3, ``alleles`` (the three
    *names*), ``variants`` (one dict per variant) and, per species,
    ``alleles`` ``(top, bottom)`` allele indices (0 wt, 1 mut1, 2 mut2),
    ``dtm``, ``site``.  Raises ``ValueError`` for an indel, a variant of
    more than one base, identical alleles or adjacent variant bases (a
    tandem mismatch is not modelled)."""
    seqs = [_clean(x, w) for x, w in ((wt, "wildtype amplicon"),
                                      (mut1, "first mutant amplicon"),
                                      (mut2, "second mutant amplicon"))]
    if len({len(x) for x in seqs}) != 1:
        raise ValueError("three-allele simulation needs single-base "
                         "variants: the three amplicons differ in length")
    if len(set(seqs)) != 3:
        raise ValueError("the three alleles must all differ")
    if mismatch_params not in MISMATCH_PARAMS:
        raise ValueError(f"mismatch_params must be one of "
                         f"{', '.join(MISMATCH_PARAMS)}")
    variants = []
    for m in seqs[1:]:
        d = [k for k in range(len(m)) if m[k] != seqs[0][k]]
        if len(d) != 1:
            raise ValueError("each variant must change exactly one base of "
                             "the wildtype")
        variants.append(d[0])
    side = norm_clamp_side(clamp_side)
    clamp = _clean(clamp_seq, "clamp sequence") if (side and clamp_seq) \
        else ""
    if variants[0] != variants[1] and abs(variants[0] - variants[1]) < 2:
        raise ValueError("the two variants are on neighbouring bases: their "
                         "heteroduplex is a tandem mismatch, not modelled")
    return _predict_three(tuple(seqs), clamp, side, float(na),
                          mismatch_params, tuple(names))


@functools.lru_cache(maxsize=64)
def _predict_three_cached(seqs, clamp, side, na, params, names):
    frags = []
    off = 0
    for x in seqs:
        f, off = attach_clamp(x, clamp, side)
        frags.append(f)
    side = side if clamp else None
    sites = sorted({k + off for k in range(len(seqs[0]))
                    if len({x[k] for x in seqs}) > 1})
    homo = [_homo_profile(f, na) for f in frags]
    p0 = homo[0]
    warnings = []
    flags = {"lowest_domain": True, "placeholder_ddg": False,
             "indel": False, "homoduplex_tie": False, "co_migration": []}

    def stability(prof):
        best = None
        for v in sites:
            d = prof[v] - p0[v]
            if best is None or abs(d) > abs(best[0]) + 1e-9:
                best = (d, v)
        return best

    species = []
    for i, f in enumerate(frags):
        d, v = stability(homo[i])
        base = f[v]
        species.append({"kind": "homoduplex", "allele": seqs[i][v - off],
                        "alleles": (i, i), "label": f"{base}/{base}"
                        if len(sites) == 1 else f"{names[i]}/{names[i]}",
                        "top": None, "bottom": None, "mismatch": None,
                        "ddg": None, "dtm": d, "site": v,
                        "tm_site": homo[i][v]})
    for i in range(3):
        for j in range(3):
            if i == j:
                continue
            top, oth = frags[i], frags[j]
            mm_sites, labels, mms, ddgs = [], [], [], []
            for v in sites:
                if top[v] == oth[v]:
                    continue
                t, b = top[v], oth[v].translate(_COMP)
                mm = mismatch_type(t, b)
                terms, ddg = _mismatch_terms(top, oth, v, mm, params)
                mm_sites.append((v, terms))
                labels.append(f"{t}\u00b7{b}")
                mms.append(mm)
                ddgs.append(ddg)
                if mm in PLACEHOLDER_DDG and params == "kras-fit":
                    flags["placeholder_ddg"] = True
            prof = _het_profile_multi(top, oth, tuple(mm_sites), na)
            d, v = stability(prof)
            species.append({
                "kind": "heteroduplex", "allele": None, "alleles": (i, j),
                "label": " + ".join(labels), "top": None, "bottom": None,
                "mismatch": "+".join(mms), "ddg": ddgs[0] if len(ddgs) == 1
                else ddgs, "dtm": d, "site": v, "tm_site": prof[v]})
    if any(math.isnan(s["tm_site"]) for s in species):
        raise ValueError("a variant base does not melt inside the 40-120 "
                         "\u00b0C scan; no prediction possible")
    if flags["placeholder_ddg"]:
        warnings.append("an A\u00b7A / T\u00b7T mismatch has no data "
                        "(placeholder ddG 4.0 kcal/mol): those "
                        "heteroduplexes are placed by a guess")
    if len(sites) == 2:
        dom = _domain(p0, sites[0])
        if not dom[0] <= sites[1] <= dom[1]:
            warnings.append(
                "the two variants are in different melting domains: each "
                "duplex is placed by the variant base that changes it most; "
                "the double-mismatch heteroduplexes are the least certain")
    species.sort(key=lambda s: -s["dtm"])
    nh = ne = 0
    for s in species:
        if s["kind"] == "homoduplex":
            nh += 1
            s["name"] = f"Homo{nh}"
        else:
            ne += 1
            s["name"] = f"Hetero{ne}"
    for a, b in zip(species, species[1:]):
        if abs(a["dtm"] - b["dtm"]) < TIE_TOL:
            flags["co_migration"].append((a["name"], b["name"]))
    if flags["co_migration"]:
        flags["homoduplex_tie"] = any(
            a.startswith("Homo") and b.startswith("Homo")
            for a, b in flags["co_migration"])
        warnings.append(
            "may co-migrate (< 0.1 \u00b0C apart): " + ", ".join(
                f"{a} / {b}" for a, b in flags["co_migration"]))
    amp = [x for x in p0[off:off + len(seqs[0])] if not math.isnan(x)]
    if amp:
        low = sorted(amp)[len(amp) // 10]
        far = [v for v in sites if p0[v] - low > LOW_DOMAIN_TOL]
        if far:
            flags["lowest_domain"] = False
            warnings.append(
                f"variant base {far[0] - off + 1} is not in the lowest-"
                f"melting domain (Tm {p0[far[0]]:.1f} \u00b0C vs lowest "
                f"~{low:.1f} \u00b0C); fragments like this fitted worst")
    t0 = species[0]["dtm"]
    span = t0 - species[-1]["dtm"]
    pattern = [round((t0 - s["dtm"]) / span, 3) if span > 0 else 0.0
               for s in species]
    out = []
    for s in species:
        out.append({
            "name": s["name"], "kind": s["kind"], "label": s["label"],
            "allele": s["allele"], "alleles": s["alleles"],
            "pair": " / ".join(names[k] for k in s["alleles"]),
            "top": s["top"], "bottom": s["bottom"],
            "mismatch": s["mismatch"], "ddg": s["ddg"],
            "tm_site": _r3(s["tm_site"]), "dtm": _r3(s["dtm"]),
            "site": s["site"] - off + 1, "tm_domain": float("nan")})
    vinfo = []
    for k, x in enumerate(seqs[1:], start=1):
        v = next(i for i in range(len(x)) if x[i] != seqs[0][i])
        vinfo.append({"name": names[k], "pos": v + 1, "ref": seqs[0][v],
                      "alt": x[v], "type": "snv"})
    return {
        "n_alleles": 3, "alleles": list(names), "variants": vinfo,
        "species": out,
        "order": " ".join(s["label"] for s in out),
        "pattern_model": pattern, "pattern_empirical": None,
        "variant": dict(vinfo[0]),
        "fragment": {"length": len(frags[0]), "clamp_side": side,
                     "clamp_len": len(clamp) if side else 0,
                     "variant_index": sites[0]},
        "flags": flags, "warnings": warnings, "na": na, "measure": "site",
        "mismatch_params": params,
        "model": (MODEL if params == "kras-fit" else MODEL_NN)
        + "; three alleles: per species the largest Tm change from the "
          "wildtype at the variant bases",
        "model_version": MODEL_VERSION,
    }


def _predict_three(seqs, clamp, side, na, params, names):
    import copy
    return copy.deepcopy(_predict_three_cached(seqs, clamp, side, na,
                                               params, names))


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
                 clamp_side="5'", na: float = 0.013,
                 mismatch_params: str = DEFAULT_MISMATCH_PARAMS) -> dict:
    """Predicted CTCE peaks for a wildtype/mutant amplicon pair (both
    5'->3', without clamp).  A same-length pair differing at one base is an
    SNV and gets all four species; anything else gets the homoduplex order
    only.  *mismatch_params* picks the heteroduplex mismatch parameters
    (:data:`MISMATCH_PARAMS`).  See the module docstring for the returned
    keys."""
    wt = _clean(wt, "wildtype amplicon")
    mut = _clean(mut, "mutant amplicon")
    if wt == mut:
        raise ValueError("wildtype and mutant are identical")
    side = norm_clamp_side(clamp_side)
    clamp = _clean(clamp_seq, "clamp sequence") if (side and clamp_seq) \
        else ""
    if mismatch_params not in MISMATCH_PARAMS:
        raise ValueError(f"mismatch_params must be one of "
                         f"{', '.join(MISMATCH_PARAMS)}, not "
                         f"{mismatch_params!r}")
    return _predict(wt, mut, clamp, side, float(na), mismatch_params)


@functools.lru_cache(maxsize=256)
def _predict_cached(wt, mut, clamp, side, na, params=DEFAULT_MISMATCH_PARAMS):
    return _predict_uncached(wt, mut, clamp, side, na, params)


def _predict(wt, mut, clamp, side, na, params=DEFAULT_MISMATCH_PARAMS):
    import copy
    return copy.deepcopy(_predict_cached(wt, mut, clamp, side, na, params))


def _predict_uncached(wt, mut, clamp, side, na,
                      params=DEFAULT_MISMATCH_PARAMS):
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
            terms, ddg = _mismatch_terms(s_top, s_bot, v, mm, params)
            ph = _het_profile(s_top, s_bot, v, terms, na)
            species.append(
                {"kind": "heteroduplex", "allele": None,
                 "label": f"{top}\u00b7{bottom}", "top": top,
                 "bottom": bottom, "mismatch": mm, "ddg": ddg,
                 "tm_site": ph[v], "tm_domain": dom_mean(ph)})
            if mm in PLACEHOLDER_DDG and params == "kras-fit":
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
        if len(ref) == len(alt) and len(ref) > 1:
            warnings.append(
                f"{len(ref)}-base substitution (tandem mismatch): only the "
                "homoduplex order is predicted; heteroduplexes not modelled")
        else:
            warnings.append(
                "indel: only the homoduplex order is predicted; "
                "heteroduplex (bulge) order is not modelled")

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
        "mismatch_params": params,
        "model": MODEL if params == "kras-fit" else MODEL_NN,
        "model_version": MODEL_VERSION,
    }


def predict_peaks(amplicon: str, pos: int, alt: str,
                  clamp_seq: str = DEFAULT_CLAMP, clamp_side="5'",
                  na: float = 0.013,
                  mismatch_params: str = DEFAULT_MISMATCH_PARAMS) -> dict:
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
                       na=na, mismatch_params=mismatch_params)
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
             f"{fr['clamp_side'] or 'none'}, Na {pred['na']} M, mismatch "
             f"params {pred.get('mismatch_params', 'kras-fit')}",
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
