"""Whole-domain melting measures for the 2007 fragments (and BRAF D594G/V600E,
rs1695 T9): per species (two homoduplexes, two heteroduplexes on a grid of
mismatch penalties) the open probability of every base on a temperature
scan, cached in an .npz, and from it several "effective Tm" measures written
as data_<measure>.json in the format of data.json, so fit.py / validate.py
run on them unchanged (HETFIT_DATA=data_<measure>.json).

    python domain.py            # scan (a few minutes) + write the measures
"""
import os, sys, json, math
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", ".."))
import numpy as np
from varmelt import hetmelt as H, reference as R

CACHE = os.environ.get("HETFIT_CACHE", os.path.join(HERE, "open_cache.npz"))
NA = 0.013
TS = np.round(np.arange(54.0, 88.0001, 0.2), 2)      # deg C
GRID = [0.5 * k for k in range(0, 13)]                # 0..6 kcal/mol


def p_open_scan(n, weights):
    C1, C2 = R._muex(n)
    out = np.empty((len(TS), n), np.float32)
    for j, t in enumerate(TS):
        a = R._partition(*weights(t + 273.0), C1, C2)
        out[j] = [1.0 - R._p_closed(i, *a, n) for i in range(1, n + 1)]
    return out


def homo_w(seq):
    k = R._stack_keys(seq)
    return lambda tk: R._s_nn(k, tk, NA)


def het_w(top, oth, v, ddg):
    n = len(top); kx = R._stack_keys(top); ky = R._stack_keys(oth)
    sites = [(k, t) for k, t in zip((v + 1, v + 2), H._stack_terms(ddg)) if 2 <= k <= n]
    def w(tk):
        sx, _ = R._s_nn(kx, tk, NA); sy, _ = R._s_nn(ky, tk, NA)
        for k, (dh, ds) in sites:
            sx[k] = math.sqrt(sx[k] * sy[k]) * math.exp(-1000.0 * (dh - tk * ds / 1000.0) / (H.RCAL * tk))
        s_rl = [0.0] * (n + 2)
        for i in range(2, n + 1):
            s_rl[n + 2 - i] = sx[i]
        return sx, s_rl
    return w


def species(fx, fy, i):
    """dict name -> p_open array: hx, hy, het<k>_g<j> (k = 0: x top), het<k>_nn."""
    out = {"hx": p_open_scan(len(fx), homo_w(fx)), "hy": p_open_scan(len(fy), homo_w(fy))}
    for k, (top, oth) in enumerate(((fx, fy), (fy, fx))):
        for j, g in enumerate(GRID):
            out[f"het{k}_g{j}"] = p_open_scan(len(fx), het_w(top, oth, i, g))
        out[f"het{k}_nn"] = p_open_scan(len(fx), het_w(top, oth, i, H.nn_stack_terms(top, oth, i)))
    return out


def sequences():
    """(group, name, fx, fy, i, obs) as in build.py."""
    from varmelt.gui.examples import braf_ctce_2005_items
    pred = os.environ.get("HETFIT_PRED", os.path.join(HERE, "pred"))
    obs = json.load(open(os.path.join(HERE, "fig56.json")))
    obs["27"] = [(255.07 - 182.10) / 90.02] + obs["27"][1:]
    def clamp(wt, mut, side):
        fx, _ = H.attach_clamp(wt.upper(), H.DEFAULT_CLAMP, side)
        fy, _ = H.attach_clamp(mut.upper(), H.DEFAULT_CLAMP, side)
        i = [k for k in range(len(fx)) if fx[k] != fy[k]]; assert len(i) == 1
        return fx, fy, i[0]
    out = []
    for n in range(1, 28):
        try: d = json.load(open(os.path.join(pred, f"{n}.json")))
        except Exception: continue
        amp = d["source"]["amplicon"]; v = d["variant"]
        mut = amp[:v["pos"] - 1] + v["alt"] + amp[v["pos"]:]
        out.append(("frags", f"#{n}", *clamp(amp, mut, "5'"), obs[str(n)]))
    for it in braf_ctce_2005_items():
        if "D594G" in it.name or "V600E" in it.name:
            out.append(("braf", it.name, *clamp(it.wt, it.mut, it.clamp), None))
    p = json.load(open(os.path.join(HERE, "rs1695_GSTP1_CTCE.json")))["items"][0]
    out.append(("t9", "rs1695", *clamp(p["wt"], p["mut"], "5'"), None))
    return out


def scan_all():
    seqs = sequences()
    keep = json.load(open(os.path.join(HERE, "data.json")))
    names = {e["name"] for g in ("frags", "braf", "t9") for e in keep[g]}
    seqs = [s for s in seqs if s[1] in names]
    if os.path.exists(CACHE):
        z = np.load(CACHE, allow_pickle=True)
        return seqs, z["arr"].item()
    from multiprocessing import Pool
    with Pool(int(os.environ.get("HETFIT_PROCS", os.cpu_count() or 1))) as pool:
        res = pool.starmap(species, [(fx, fy, i) for g, name, fx, fy, i, _ in seqs])
    arr = {s[1]: r for s, r in zip(seqs, res)}
    np.savez_compressed(CACHE, arr=np.array(arr, dtype=object))
    return seqs, arr


def cross(curve, level):
    """First temperature (deg C, interpolated) where *curve* (rising in T) reaches *level*."""
    c = np.asarray(curve, float)
    k = np.argmax(c >= level)
    if c[k] < level:
        return float("nan")
    if k == 0:
        return float(TS[0])
    return float(TS[k - 1] + (level - c[k - 1]) / (c[k] - c[k - 1]) * (TS[k] - TS[k - 1]))


def domain_of(p_wt, i, delta=1.0):
    """Bases of the wild type's melting domain holding site *i*: contiguous
    bases whose half-open temperature is within *delta* of the site's."""
    tm = np.array([cross(p_wt[:, b], 0.5) for b in range(p_wt.shape[1])])
    lo = hi = i
    while lo > 0 and abs(tm[lo - 1] - tm[i]) <= delta: lo -= 1
    while hi < len(tm) - 1 and abs(tm[hi + 1] - tm[i]) <= delta: hi += 1
    return np.arange(lo, hi + 1), tm


MEASURES = {
    "site":     lambda p, i, dom: cross(p[:, i], 0.5),
    "dom50":    lambda p, i, dom: cross(p[:, dom].mean(1), 0.5),
    "dom20":    lambda p, i, dom: cross(p[:, dom].mean(1), 0.2),
    "dom80":    lambda p, i, dom: cross(p[:, dom].mean(1), 0.8),
    "openhalf": lambda p, i, dom: cross(p.sum(1), len(dom) / 2.0),
    "win3":     lambda p, i, dom: cross(p[:, max(0, i - 3): i + 4].mean(1), 0.5),
    "win7":     lambda p, i, dom: cross(p[:, max(0, i - 7): i + 8].mean(1), 0.5),
    "win15":    lambda p, i, dom: cross(p[:, max(0, i - 15): i + 16].mean(1), 0.5),
}


def write(measure, delta=1.0):
    seqs, arr = scan_all()
    f = MEASURES[measure]
    data = {"grid": GRID, "frags": [], "braf": [], "t9": [], "measure": measure}
    for g, name, fx, fy, i, obs in seqs:
        a = arr[name]
        dom, _ = domain_of(a["hx"], i, delta)
        e = {"name": name, "homo": [f(a["hx"], i, dom), f(a["hy"], i, dom)], "hets": [],
             "len": len(fx), "i": i, "dom": [int(dom[0]), int(dom[-1])]}
        for k, (top, oth) in enumerate(((fx, fy), (fy, fx))):
            t, b = top[i], oth[i].translate(H._COMP)
            terms = H.nn_stack_terms(top, oth, i)
            e["hets"].append({"label": f"{t}\u00b7{b}", "mm": H.mismatch_type(t, b),
                              "nn37": H.stack_ddg(terms), "nn_tm": f(a[f"het{k}_nn"], i, dom),
                              "grid": [f(a[f"het{k}_g{j}"], i, dom) for j in range(len(GRID))]})
        if obs is not None: e["obs"] = obs
        data[g].append(e)
    json.dump(data, open(os.path.join(HERE, f"data_{measure}.json"), "w"))
    return data


if __name__ == "__main__":
    for m in (sys.argv[1:] or MEASURES):
        d = write(m); print("wrote", m, flush=True)
