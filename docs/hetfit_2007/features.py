"""Does what the site model leaves unexplained follow simple sequence features?
For the 24 fragments: residuals of the kras-fit gap ratios (homo gap / far het
gap, first het gap / far het gap) against fragment length, the variant's
distance from the clamp and from the far end, GC of the nearest and further
neighbours, mismatch pair, and the size of the melting domain and the
variant's distance from its edges (site-Tm profile, within 1 deg C).
Pearson r; with n = 24, |r| > 0.40 is p < 0.05 before multiple testing."""
import os, sys, json
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
from fit import D, KRAS, ratios, obs_ratios
from domain import sequences
from varmelt import reference as R, hetmelt as H

CLAMP = len(H.DEFAULT_CLAMP)
seqs = {s[1]: s for s in sequences()}


def gc(s): return sum(c in "GC" for c in s) / max(1, len(s))


rows = []
for e in D["frags"]:
    _, name, fx, fy, i, _ = seqs[e["name"]]
    prof = np.array(R.calc_tm_profile(fx, Na=0.013))
    lo = hi = i
    while lo > 0 and abs(prof[lo - 1] - prof[i]) <= 1.0: lo -= 1
    while hi < len(prof) - 1 and abs(prof[hi + 1] - prof[i]) <= 1.0: hi += 1
    flank = lambda a, b: fx[max(0, i - b): max(0, i - a + 1)] + fx[i + a: i + b + 1]
    m, o = ratios(e, KRAS), obs_ratios(e)
    rows.append({
        "name": e["name"], "res_homo": m[0] - o[0], "res_het1": m[1] - o[1],
        "obs_het_spread": (e["obs"][2] - e["obs"][1]) / e["obs"][2],
        "length": len(fx), "from_clamp": i - CLAMP, "from_far_end": len(fx) - 1 - i,
        "gc_nn(+-1)": gc(flank(1, 1)), "gc_+-2..3": gc(flank(2, 3)), "gc_+-4..10": gc(flank(4, 10)),
        "pair_GC/AT(0/1)": float(set(e["hets"][0]["mm"]) in ({"A", "C"}, {"G", "T"})),
        "domain_len": hi - lo + 1, "to_domain_edge": min(i - lo, hi - i),
        "domain_Tm": float(prof[lo:hi + 1].mean()), "Tm_rest-domain": float(np.nanmax(prof[CLAMP:]) - prof[i]),
    })

feats = [k for k in rows[0] if k not in ("name", "res_homo", "res_het1", "obs_het_spread")]
print(f"{'feature':18s} {'r(res homo)':>12s} {'r(res het1)':>12s} {'r(obs het spread)':>18s}")
for f in feats:
    x = np.array([r[f] for r in rows], float)
    cs = [np.corrcoef(x, [r[t] for r in rows])[0, 1] for t in ("res_homo", "res_het1", "obs_het_spread")]
    flag = " *" if max(abs(c) for c in cs) > 0.40 else ""
    print(f"{f:18s} " + " ".join(f"{c:+12.2f}" for c in cs[:2]) + f" {cs[2]:+18.2f}{flag}")
json.dump(rows, open(os.path.join(HERE, "features.json"), "w"), indent=0)
