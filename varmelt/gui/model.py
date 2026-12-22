"""Project model for the MeltScope GUI.

A :class:`Project` holds the settings (Na+) and a list of :class:`Item`
records describing pasted amplicons.  Each item is either a bare stranded
amplicon (``"seq"``) or a wildtype/mutant pair (``"pair"``); the melting
profiles and the "primer set" (first/last 20 bases + GC clamp) are computed
on demand with the exact same CLI/web engine, so a desktop project can be
saved to disk and reopened to revisit or adjust results.
"""
from dataclasses import dataclass, field

from .. import cli
from .. import primers as pr

APP_NAME = "MeltScope"
APP_VERSION = "0.4.0"
SCHEMA_VERSION = 1
CLAMP_SIDES = ["5'", "3'", "none"]


@dataclass
class Item:
    kind: str                 # "seq" | "pair"
    name: str
    clamp: str = "5'"
    seq: str = ""
    wt: str = ""
    mut: str = ""
    plot: bool = True         # whether the GUI shows this item's chart
    result: dict = field(default=None, repr=False)
    error: str = field(default="", repr=False)
    mama_sets: list = field(default=None, repr=False)

    def compute(self, na: float) -> "Item":
        """Re-run the melting/primers pipeline with the current settings."""
        try:
            if self.kind == "seq":
                self.result = cli.analyze_sequence(self.seq, name=self.name,
                                                   clamp=self.clamp, na=na)
            else:
                self.result = cli.analyze_sequence_pair(
                    self.wt, self.mut, name=self.name,
                    clamp=self.clamp, na=na)
            self.error = ""
            if self.mama_sets and self.result:
                self.result["mama"] = True
                self.result["mama_sets"] = self.mama_sets
                self.result["clamp"] = "none"
        except Exception as exc:                            # noqa: BLE001
            self.result = None
            self.error = str(exc)
        return self

    def kind_label(self) -> str:
        return "sequence" if self.kind == "seq" else "wt/mut pair"

    def clamp_side(self):
        it = self.pair()
        return it.clamp_position if it is not None else None

    def clamp_length(self):
        return len(pr.GC_CLAMP) if self.clamp_side() else 0

    def fragment_length(self):
        """Length of the physical melting fragment: the amplicon plus the
        GC-clamp bases attached to it (the clamp is real DNA in the melt
        profile, though it is not part of the reported primers)."""
        r = self.result
        if not r:
            return 0
        pair = self.pair()
        amplicon = pair.product_length if pair else len(r["refseq"])
        return amplicon + self.clamp_length()

    def pair(self):
        r = self.result
        if r and r.get("pairs"):
            return r["pairs"][0]
        return None

    def mark_idx(self):
        """Index of the mutation/variant base in the plotted sequence."""
        r = self.result
        if r and r.get("paired") and r.get("idx") is not None:
            return r["idx"]
        return None

    def fragment_profiles(self, na: float) -> dict:
        """Per-base melt profiles of the *physical fragment*, i.e. the
        amplicon with the GC-clamp oligo appended to the end it occupies
        (same convention as the web overview / ``report.render_fragment_svg``);
        the clamp therefore contributes real bases to the melting curve.
        """
        from .. import reference as refmod
        from ..primers import GC_CLAMP
        from ..report import _fragment_variant, clamped_pair_melt, \
            clamp_fragment
        r = self.result
        if not r or self.error:
            return None
        ref_seq = r["refseq"]
        alt_seq = r.get("altseq") or ref_seq
        paired = bool(r.get("paired"))
        ps, pe = 0, len(ref_seq) - 1

        side = self.clamp_side()
        if side not in ("5'", "3'"):
            side = None
        frag_ref = ref_seq[ps:pe + 1] if ps <= pe else ""
        # The item holds the whole wt and mutant amplicons; never trim the
        # mutant to the wildtype length (that cut the end, incl. the
        # reverse-primer site, off an insertion mutant).
        frag_alt = alt_seq if ps <= pe else ""
        if paired:
            # The same clamped melt that gave the item's ΔTm / Δarea
            # (cli.analyze_sequence_pair); reused when it matches this Na
            # and clamp, so the plotted curves are the reported numbers.
            fr = r.get("frag")
            if not (fr and fr.get("na") == na
                    and fr.get("clamp_side") == side
                    and fr.get("frag_ref") == clamp_fragment(frag_ref,
                                                             side)[0]
                    and fr.get("frag_alt") == clamp_fragment(frag_alt,
                                                             side)[0]):
                fr = clamped_pair_melt(frag_ref, frag_alt, side, na=na)
            frag_ref_c, frag_alt_c = fr["frag_ref"], fr["frag_alt"]
            clamp_len = fr["clamp_len"]
            ref_prof = fr["frag_ref_prof"]
            alt_prof = fr["frag_alt_prof"]
        else:
            frag_ref_c, clamp_len = clamp_fragment(frag_ref, side)
            frag_alt_c = frag_ref_c
            ref_prof = refmod.calc_tm_profile(frag_ref_c, Na=na)
            alt_prof = None

        var_idx = self.mark_idx()
        mark = None
        if var_idx is not None and ps <= var_idx <= pe:
            mark, _ = _fragment_variant(
                len(frag_ref), side, len(GC_CLAMP), var_idx, ps, pe)
        indel = (len(frag_ref_c) - len(frag_alt_c)
                 if alt_prof is not None else 0)
        return {"seq": frag_ref_c, "alt_seq": frag_alt_c if paired else None,
                "ref_prof": ref_prof,
                "alt_prof": alt_prof, "clamp_len": clamp_len,
                "clamp_side": side, "mark_idx": mark, "indel": indel,
                "paired": paired}

    def predicted_peaks(self, na: float):
        """Predicted CTCE peak order (:func:`varmelt.hetmelt.predict_pair`)
        of a computed wt/mut pair item on its clamp side, or ``None`` (not a
        pair, a MAMA item, an error, or nothing predictable).  hetmelt
        memoises the prediction per (wt, mut, clamp, Na), so redrawing the
        info panel does not melt again."""
        from .. import hetmelt
        r = self.result
        if (self.error or not r or not r.get("paired") or r.get("mama")
                or self.kind != "pair"):
            return None
        try:
            return hetmelt.predict_pair(r["refseq"], r["altseq"],
                                        clamp_seq=pr.GC_CLAMP,
                                        clamp_side=self.clamp_side(), na=na)
        except Exception:                                   # noqa: BLE001
            return None

    def heteroduplex_profiles(self, na: float, fd: dict = None):
        """Per-base melting maps of the two heteroduplexes of a wt/mut SNV
        pair item, on the plotted (clamped) fragment, each with its elution
        position from :meth:`predicted_peaks`, in elution order: a list of
        dicts ``label``
        ("G\u00b7T"), ``profile``, ``peak`` (1-based, or ``None``) and
        ``order`` (the predicted order line).  ``[]`` for a single
        sequence, a MAMA item, an indel or an error.  Both hetmelt calls
        are memoised, so a redraw does not melt again.  *fd* is this item's
        :meth:`fragment_profiles` result when the caller already has it."""
        from .. import hetmelt
        r = self.result
        if (self.error or not r or not r.get("paired") or r.get("mama")
                or self.kind != "pair"):
            return []
        fd = fd or self.fragment_profiles(na)
        if not fd or not fd.get("alt_seq") or fd.get("indel"):
            return []
        try:
            hets = hetmelt.heteroduplex_profiles(fd["seq"], fd["alt_seq"],
                                                 na=na)
        except Exception:                                   # noqa: BLE001
            return []
        pred = self.predicted_peaks(na)
        labels = ([s["label"] for s in pred["species"]] if pred else [])
        order = hetmelt.summary_line(pred) if pred else ""
        for h in hets:
            h["peak"] = (labels.index(h["label"]) + 1
                         if h["label"] in labels else None)
            h["order"] = order
        # earlier-eluting heteroduplex first (it gets the dotted line)
        hets.sort(key=lambda h: h["peak"] or 99)
        return hets

    def to_dict(self) -> dict:
        d = {"kind": self.kind, "name": self.name, "clamp": self.clamp,
             "plot": bool(self.plot)}
        if self.kind == "seq":
            d["seq"] = self.seq
        else:
            d["wt"] = self.wt
            d["mut"] = self.mut
        if self.mama_sets:
            d["mama_sets"] = self.mama_sets
        return d

    @classmethod
    def from_dict(cls, d: dict) -> "Item":
        it = cls(kind=d.get("kind", "seq"),
                 name=d.get("name", "untitled"),
                 clamp=d.get("clamp", "5'"),
                 seq=d.get("seq", ""),
                 wt=d.get("wt", ""),
                 mut=d.get("mut", ""),
                 plot=bool(d.get("plot", True)))
        if d.get("mama_sets"):
            it.mama_sets = d["mama_sets"]
        return it


class Project:
    """Open project: settings plus the pasted-sequence items."""

    def __init__(self, na: float = 0.013):
        self.na = na
        self.items: list = []

    def add(self, item: Item) -> None:
        self.items.append(item)

    def to_dict(self) -> dict:
        return {"app": APP_NAME, "version": SCHEMA_VERSION,
                "na": self.na, "items": [i.to_dict() for i in self.items]}

    @classmethod
    def from_dict(cls, d: dict) -> "Project":
        p = cls(na=float(d.get("na", 0.013)))
        for it in d.get("items", []):
            p.items.append(Item.from_dict(it))
        return p

    def save(self, path: str) -> None:
        import json
        with open(path, "w", encoding="utf-8") as fh:
            json.dump(self.to_dict(), fh, indent=2)

    @classmethod
    def load(cls, path: str) -> "Project":
        import json
        with open(path, "r", encoding="utf-8") as fh:
            return cls.from_dict(json.load(fh))