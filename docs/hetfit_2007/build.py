"""Dataset for refitting heteroduplex mismatch penalties: per fragment the
homoduplex site Tm, and per heteroduplex its site Tm on a grid of evenly
split penalties ddG (kcal/mol), plus the santalucia-nn per-stack terms."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))

import json, os, sys
sys.path.insert(0, os.path.join(HERE, "..", ".."))
from varmelt import hetmelt as H, reference as R
from varmelt.gui.examples import braf_ctce_2005_items
B = HERE   # fig56.json here; pred/<n>.json from varmelt.peaks (see README)
GRID = [0.25 * k for k in range(0, 49)]          # 0..12 kcal/mol
NA = 0.013
def entry(name, wt, mut, side, clamp=H.DEFAULT_CLAMP):
    fx, off = H.attach_clamp(wt.upper(), clamp, side)
    fy, _ = H.attach_clamp(mut.upper(), clamp, side)
    i = [k for k in range(len(fx)) if fx[k] != fy[k]]
    assert len(i) == 1, name
    i = i[0]
    hx = R.calc_tm_profile(fx, Na=NA)[i]; hy = R.calc_tm_profile(fy, Na=NA)[i]
    hets = []
    for top, oth in ((fx, fy), (fy, fx)):
        t, b = top[i], oth[i].translate(H._COMP)
        terms = H.nn_stack_terms(top, oth, i)
        nn_tm = H._het_profile(top, oth, i, terms, NA)[i]
        hets.append({"label": f"{t}\u00b7{b}", "mm": H.mismatch_type(t, b),
                     "nn_terms": terms, "nn37": H.stack_ddg(terms), "nn_tm": nn_tm,
                     "grid": [H._het_profile(top, oth, i, g, NA)[i] for g in GRID]})
    return {"name": name, "homo": [hx, hy], "hets": hets, "len": len(fx), "i": i}
data = {"grid": GRID, "frags": [], "braf": [], "t9": []}
obs = json.load(open(os.path.join(B, "fig56.json")))
obs["27"] = [(255.07 - 182.10) / 90.02] + obs["27"][1:]
for n in range(1, 28):
    f = os.path.join(B, "pred", f"{n}.json")
    try: d = json.load(open(f))
    except Exception: continue
    amp = d["source"]["amplicon"]; v = d["variant"]
    mut = amp[:v["pos"] - 1] + v["alt"] + amp[v["pos"]:]
    e = entry(f"#{n}", amp, mut, "5'"); e["obs"] = obs[str(n)]; e["warn"] = bool(d.get("warnings"))
    data["frags"].append(e); print(e["name"], [h["label"] for h in e["hets"]], flush=True)
for it in braf_ctce_2005_items():
    if "D594G" in it.name or "V600E" in it.name:
        data["braf"].append(entry(it.name, it.wt, it.mut, it.clamp))
        print(it.name, it.clamp)
p = json.load(open(os.path.join(HERE, "rs1695_GSTP1_CTCE.json")))["items"][0]
data["t9"].append(entry("rs1695", p["wt"], p["mut"], "5'"))
json.dump(data, open(HERE + "/data.json", "w"))
print("done", len(data["frags"]))
