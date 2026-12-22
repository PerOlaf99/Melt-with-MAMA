"""Predicted CTCE peaks from the command line (``python -m varmelt.peaks``).

Three ways to give the variant::

    python -m varmelt.peaks --amplicon SEQ --pos 88 --alt G
    python -m varmelt.peaks --wt WTSEQ --mut MUTSEQ
    python -m varmelt.peaks --rsid rs1695 --fwd ACCCCAGGGCTCTATGGGAA \\
        --rev TGAGGGCACAAGAAGCCCCT --genome hg38

Sequences are 5'->3' and **without** the GC clamp; ``--pos`` is 1-based in
the amplicon.  With ``--rsid`` the amplicon is cut out of the genome between
the two primers (either genomic strand; the forward primer's strand becomes
the top strand) and the dbSNP alternative allele is applied (``--alt``
overrides it for multi-allelic SNPs).  This route needs the network (NCBI
and UCSC) unless ``--2bit`` points to a local genome.

Options: ``--clamp-side 5|3|none`` (default 5: clamp on the forward
primer), ``--clamp-seq`` (default MeltScope's 42-nt clamp), ``--na``
(default 0.013 M), ``--mismatch-params kras-fit|santalucia-nn`` (default
kras-fit, see :mod:`varmelt.hetmelt`), ``--json``.

``--json`` prints the :func:`varmelt.hetmelt.predict_peaks` dict (keys are
documented in :mod:`varmelt.hetmelt`; stable for Limoncello) plus
``source``: ``None`` for ``--amplicon``/``--wt``, and for ``--rsid`` a dict
``{"rsid", "genome", "chrom", "pos" (1-based genomic), "ref", "alt"
(dbSNP, plus strand), "strand" ("+"/"-": genomic strand of the amplicon's
top strand), "amplicon_start", "amplicon_end" (1-based genomic, inclusive),
"amplicon"}``.  Without ``--json`` a short table is printed.  On error the
exit code is 1 (2 for bad arguments) and the message goes to stderr.
"""
import argparse
import json
import sys

from . import hetmelt as H


def _subseq_hits(seq, sub):
    hits, i = [], seq.find(sub)
    while i != -1:
        hits.append(i)
        i = seq.find(sub, i + 1)
    return hits


def _place(seq, fwd, rev, v0, v1):
    """Shortest product of *fwd*/*rev* on *seq* (plus strand) covering the
    variant bases v0..v1 (0-based, inclusive); ``(ps, pe)`` or ``None``."""
    best = None
    for ps in _subseq_hits(seq, fwd):
        for j in _subseq_hits(seq, H._rc(rev)):
            pe = j + len(rev) - 1
            if ps <= v0 and v1 <= pe and (best is None
                                          or pe - ps < best[1] - best[0]):
                best = (ps, pe)
    return best


def amplicon_from_rsid(rsid, fwd, rev, genome="hg38", alt=None,
                       window=4000, local_2bit=None):
    """``(wt_amplicon, mut_amplicon, pos, ref, alt, source)`` for an rsID and
    a primer pair (primers without clamp).  *pos*/*ref*/*alt* are in amplicon
    (top-strand) coordinates, *pos* 1-based."""
    from . import dbsnp
    from . import genome as g
    fwd = H._clean(fwd, "forward primer")
    rev = H._clean(rev, "reverse primer")
    v = dbsnp.homologue(rsid, assembly=genome)
    ref_g = (v["ref"] or "").upper()
    alt_g = (alt or v["alt"] or "").upper()
    if alt_g == "-":
        alt_g = ""
    a = g.normalise_assembly(genome)
    chrom, start, end, _ = g.chrom_start_end(a, v["chrom"], window,
                                             v["pos"], local_2bit)
    seq = g.fetch_sequence(a, chrom, start, end, local_2bit).upper()
    idx = v["pos"] - 1 - start
    if seq[idx:idx + len(ref_g)] != ref_g:
        raise ValueError(f"dbSNP ref {ref_g or '-'} does not match {a} at "
                         f"{chrom}:{v['pos']}")
    last = idx + max(len(ref_g), 1) - 1
    hit = _place(seq, fwd, rev, idx, last)
    strand = "+"
    if hit is None:                   # primers on the minus strand
        seq_m = H._rc(seq)
        n = len(seq)
        hit = _place(seq_m, fwd, rev, n - 1 - last, n - 1 - idx)
        if hit is None:
            raise ValueError(
                f"the primer pair does not give a product covering {rsid} "
                f"({chrom}:{v['pos']}) on either strand of {a}")
        strand = "-"
        ps, pe = hit
        amp = seq_m[ps:pe + 1]
        p0 = n - 1 - last - ps
        ref_t, alt_t = H._rc(ref_g), H._rc(alt_g)
        g_start, g_end = start + n - pe, start + n - ps
    else:
        ps, pe = hit
        amp = seq[ps:pe + 1]
        p0 = idx - ps
        ref_t, alt_t = ref_g, alt_g
        g_start, g_end = start + ps + 1, start + pe + 1
    mut = amp[:p0] + alt_t + amp[p0 + len(ref_t):]
    source = {"rsid": rsid, "genome": a, "chrom": chrom, "pos": v["pos"],
              "ref": ref_g or "-", "alt": alt_g or "-", "strand": strand,
              "amplicon_start": g_start, "amplicon_end": g_end,
              "amplicon": amp}
    return amp, mut, p0 + 1, ref_t or "-", alt_t or "-", source


def build_parser():
    p = argparse.ArgumentParser(
        prog="python -m varmelt.peaks",
        description="Predict the CTCE peak order (homo- and heteroduplexes) "
                    "of a variant from melting calculations.  Order and "
                    "identity are predicted; spacing in minutes is not "
                    "(typical pattern 0 / 0.27 / 0.82 / 1).")
    p.add_argument("--amplicon", help="amplicon 5'->3' without clamp")
    p.add_argument("--pos", type=int, help="1-based variant base in "
                   "--amplicon")
    p.add_argument("--alt", help="alternative base (- = deletion); with "
                   "--rsid it overrides the dbSNP allele (plus strand)")
    p.add_argument("--wt", help="wildtype amplicon 5'->3' without clamp")
    p.add_argument("--mut", help="mutant amplicon 5'->3' without clamp")
    p.add_argument("--rsid", help="dbSNP rsID (needs --fwd/--rev)")
    p.add_argument("--fwd", help="forward primer 5'->3', without clamp")
    p.add_argument("--rev", help="reverse primer 5'->3', without clamp")
    p.add_argument("--genome", default="hg38", help="assembly (default hg38)")
    p.add_argument("--window", type=int, default=4000,
                   help="genomic window searched for the primers (bp)")
    p.add_argument("--2bit", dest="twobit", default=None,
                   help="optional local UCSC 2bit genome file")
    p.add_argument("--clamp-side", default="5",
                   help="5 (forward primer, default), 3 (reverse) or none")
    p.add_argument("--clamp-seq", default=H.DEFAULT_CLAMP,
                   help="GC clamp 5'->3' as on its primer (default: "
                        "MeltScope's 42-nt clamp)")
    p.add_argument("--na", type=float, default=0.013,
                   help="Na+ (M), default 0.013")
    p.add_argument("--mismatch-params", default=H.DEFAULT_MISMATCH_PARAMS,
                   choices=H.MISMATCH_PARAMS,
                   help="heteroduplex mismatch parameters: kras-fit (default; "
                        "one ddG per mismatch type fitted on KRAS CTCE data) "
                        "or santalucia-nn (published context-dependent "
                        "nearest-neighbour mismatch stacks)")
    p.add_argument("--json", action="store_true",
                   help="print the prediction as JSON")
    return p


def run(args) -> dict:
    side = H.norm_clamp_side(args.clamp_side)
    kw = dict(clamp_seq=args.clamp_seq, clamp_side=side, na=args.na,
              mismatch_params=args.mismatch_params)
    modes = [bool(args.amplicon), bool(args.wt or args.mut),
             bool(args.rsid)]
    if sum(modes) != 1:
        raise ValueError("give exactly one of --amplicon/--pos/--alt, "
                         "--wt/--mut or --rsid/--fwd/--rev")
    if args.amplicon:
        if args.pos is None or args.alt is None:
            raise ValueError("--amplicon needs --pos and --alt")
        out = H.predict_peaks(args.amplicon, args.pos, args.alt, **kw)
        out["source"] = None
    elif args.wt or args.mut:
        if not (args.wt and args.mut):
            raise ValueError("--wt and --mut go together")
        out = H.predict_pair(args.wt, args.mut, **kw)
        out["source"] = None
    else:
        if not (args.fwd and args.rev):
            raise ValueError("--rsid needs --fwd and --rev")
        amp, mut, pos, ref, alt, source = amplicon_from_rsid(
            args.rsid, args.fwd, args.rev, args.genome, args.alt,
            args.window, args.twobit)
        if amp == mut:
            raise ValueError(f"alt allele equals the reference at {args.rsid}")
        out = H.predict_pair(amp, mut, **kw)
        out["variant"].update({"pos": pos, "ref": ref, "alt": alt})
        fl, rl = len(args.fwd), len(args.rev)
        if pos <= fl or pos > len(amp) - rl:
            out["warnings"].append(
                "the variant lies in a primer binding site: the PCR product "
                "carries the primer base, not the variant")
        out["source"] = source
    return out


def main(argv=None) -> int:
    parser = build_parser()
    args = parser.parse_args(argv)
    try:
        out = run(args)
    except Exception as exc:                            # noqa: BLE001
        print(f"varmelt.peaks: error: {exc}", file=sys.stderr)
        return 1
    if args.json:
        print(json.dumps(out, indent=2))
    else:
        if out.get("source"):
            s = out["source"]
            print(f"{s['rsid']} {s['chrom']}:{s['pos']} {s['ref']}>{s['alt']}"
                  f" ({s['genome']}), amplicon {s['amplicon_start']}-"
                  f"{s['amplicon_end']} ({s['strand']} strand)")
        print(H.format_table(out))
    return 0


if __name__ == "__main__":
    sys.exit(main())
