import os
HERE = os.path.dirname(os.path.abspath(__file__))
import json, sys
import numpy as np
from scipy.optimize import least_squares
D = json.load(open(os.path.join(HERE, os.environ.get("HETFIT_DATA", "data.json"))))
G = np.array(D["grid"])
KRAS = {"AG": 2.61, "GT": 3.21, "GG": 3.53, "AC": 3.75, "CT": 4.25, "CC": 4.68}
ARCH = {"AG": 2.84, "GT": 3.86, "GG": 3.80, "AC": 5.64, "CT": 7.81, "CC": 8.16}
FIRST = {"GT", "AG"}                      # observed first heteroduplex, 27/27
def tm(h, g): return float(np.interp(g, G, h["grid"]))
def het_tms(e, model):
    """(Tm of first-eluting het, Tm of second) under *model*: a dict of
    constant ddG per type, 'nn', or ('hyb', a, b-dict)."""
    out = {}
    for h in e["hets"]:
        if model == "nn": t = h["nn_tm"]
        elif isinstance(model, tuple): t = tm(h, max(0.0, model[1] * h["nn37"] + model[2][h["mm"]]))
        else: t = tm(h, model[h["mm"]])
        out["first" if h["mm"] in FIRST else "second"] = t
    return out["first"], out["second"]
def ratios(e, model):
    h1 = max(e["homo"]); h2 = min(e["homo"])
    f, s = het_tms(e, model)
    low = min(f, s, h2 - 1e-6)
    return (h1 - h2) / (h1 - low), (h1 - f) / (h1 - low), (h1 - s) / (h1 - low)
def obs_ratios(e):
    o = e["obs"]; return o[0] / o[2], o[1] / o[2]
def resid(model, frags):
    r = []
    for e in frags:
        m = ratios(e, model); o = obs_ratios(e)
        r += [m[0] - o[0], m[1] - o[1]]
        # the second het should be last: penalise if the model puts the first het later
        r.append(max(0.0, m[1] - m[2]) * 3)
    return np.array(r)
F = D["frags"]
def report(name, model, frags=F):
    r = resid(model, frags)[:: 1]
    rr = np.array([x for k, x in enumerate(r) if k % 3 != 2])
    order = sum(1 for e in frags if ratios(e, model)[1] <= ratios(e, model)[2])
    c2 = np.corrcoef([obs_ratios(e)[1] for e in frags], [ratios(e, model)[1] for e in frags])[0, 1]
    print(f"{name:34s} ratio rms {np.sqrt(np.mean(rr**2)):.3f} | het order right {order}/{len(frags)} | r(het1 ratio) {c2:+.2f}")
TYPES = ["GT", "AC", "AG", "CT"]
def fit_const(frags, start=None):
    if start is None:   # the archive C·T (7.81) is off the end of a short grid
        start = ARCH if G[-1] >= 8 else KRAS
    def f(p):
        m = dict(start); m.update(dict(zip(TYPES, p)))
        prior = (np.array(p) - np.array([start[t] for t in TYPES])) / 3.0  # weak pull to the archive values
        return np.concatenate([resid(m, frags), prior * 0.05])
    b = least_squares(f, [start[t] for t in TYPES], bounds=([0.3] * 4, [12] * 4))
    m = dict(start); m.update(dict(zip(TYPES, b.x))); return m
def fit_hyb(frags):
    def f(p):
        a, *bs = p; m = ("hyb", a, dict(zip(TYPES, bs)))
        return np.concatenate([resid(m, frags), (np.array(bs) - 3.5) * 0.01])
    b = least_squares(f, [0.5, 3, 3, 3, 3], bounds=([0, -5, -5, -5, -5], [3, 12, 12, 12, 12]))
    return ("hyb", b.x[0], dict(zip(TYPES, b.x[1:])))
def loo(fitter):
    r = []
    for k, e in enumerate(F):
        m = fitter(F[:k] + F[k + 1:])
        mm = ratios(e, m); o = obs_ratios(e)
        r += [mm[0] - o[0], mm[1] - o[1]]
    return np.sqrt(np.mean(np.square(r)))
print("24 fragments, gap ratios (2-1)/(4-1) and (3-1)/(4-1), wide sweep (gaps linear in site dTm):")
report("kras-fit (current default)", KRAS)
report("archive refit (2001-02, pending)", ARCH)
report("santalucia-nn (context)", "nn")
mc = fit_const(F); report("refit per type on 24 fragments", mc)
print("   values:", {t: round(mc[t], 2) for t in TYPES})
mh = fit_hyb(F); report("hybrid a*NN + b per type", mh)
print("   a %.2f b:" % mh[1], {t: round(v, 2) for t, v in mh[2].items()})
print("leave-one-out ratio rms: refit per type %.3f, hybrid %.3f" % (loo(fit_const), loo(fit_hyb)))
for nm, m in (("kras", KRAS), ("archive", ARCH), ("nn", "nn"), ("refit", mc), ("hybrid", mh)):
    print(f"   LOO-free in-sample {nm:8s}", np.round(np.sqrt(np.mean([x**2 for k, x in enumerate(resid(m, F)) if k % 3 != 2])), 3))
json.dump({"refit": mc, "hybrid": [mh[1], mh[2]]}, open(os.path.join(HERE, os.environ.get("HETFIT_PARAMS", "params.json")), "w"))
