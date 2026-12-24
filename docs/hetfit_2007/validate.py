import os
HERE = os.path.dirname(os.path.abspath(__file__))
import json, sys
import numpy as np
from scipy.optimize import least_squares
sys.path.insert(0, HERE)
from fit import D, KRAS, ARCH, het_tms, FIRST
P = json.load(open(os.path.join(HERE, os.environ.get("HETFIT_PARAMS", "params.json"))))
MODELS = {"kras-fit": KRAS, "archive": ARCH, "nn": "nn", "refit": P["refit"], "hybrid": ("hyb", P["hybrid"][0], P["hybrid"][1])}
T = np.arange(41.5, 58, 1.0)
OBS = [np.array(v, float) for v in ([0,0,2,10,24,47,69,80,85,74,65,37,37,33,32,31,30],
       [0,2,17,48,98,157,199,209,181,163,137,84,83,79,77,72,59], [0,9,44,98,176,248,285,280,232,210,174,113,114,108,101,86,66])]
def th(x, W): return 1 / (1 + np.exp(-np.clip(x / W, -60, 60)))
def dtms(e, model, wt_is="x"):
    """dTm vs the wild type (fragment x): mut homo, first het, second het."""
    wt, mut = e["homo"] if wt_is == "x" else e["homo"][::-1]
    f, s = het_tms(e, model)
    return mut - wt, f - wt, s - wt
brca = D["frags"][0]; assert brca["name"] == "#1"
d594 = [e for e in D["braf"] if "D594G" in e["name"]][0]
v600 = [e for e in D["braf"] if "V600E" in e["name"]][0]
t9 = D["t9"][0]
for name, m in MODELS.items():
    b_mut, b_f, b_s = dtms(d594, m)
    v_mut = v600["homo"][1] - v600["homo"][0]
    t_mut, t_f, t_s = dtms(t9, m)
    # BRCA1: wt (C/C) is homo x and the most stable; peaks: mut homo, first het, second het
    c_mut, c_f, c_s = dtms(brca, m)
    DT = np.array([0, c_mut, c_f, c_s])
    CAL = {"b": [(0.0, 32.2), (b_mut, 31.8), (b_f, 35.0), (b_s, 35.5), (v_mut, 32.4)],
           "t": [(t_mut, 21.90), (0.0, 22.78), (t_f, 24.64), (t_s, 25.55)]}
    U = np.linspace(-1.5, 1.5, 31)
    def res(p, ret=False):
        R, W, T0b, sb, T0t, st, T0c, c = p
        r = []
        for (T0, s), cl in zip(((T0b, sb), (T0t, st)), CAL.values()):
            r += [(T0 / (1 - R * th(np.array(s - d), W)) - t) / 0.12 for d, t in cl]
        cr = np.array(r) * 0.12
        x = (T[:, None, None] + U) - c - DT[None, :, None]
        t = T0c / (1 - R * th(x, W).mean(2)); mk = T <= 51.6
        gg = np.concatenate([((t[:, k + 1] - t[:, 0]) * 60 - OBS[k])[mk] for k in range(3)])
        r += list(gg / 20); r.append((t[7, 0] - 26.9) / 0.25)
        return (cr, gg, t) if ret else np.array(r, float)
    b = least_squares(res, [.25, 1.47, 31.6, -3.7, 21.9, -2.9, 24.8, 49.8], bounds=([.01, .2, 10, -15, 10, -15, 10, 35], [.9, 8, 45, 10, 45, 10, 40, 65]))
    cr, gg, t = res(b.x, True)
    on = [(t[i, 1:] - t[i, 0]) * 60 for i in (2, 3)]
    print(f"{name:9s} BRCA1 dTm {c_mut:+.2f}/{c_f:+.2f}/{c_s:+.2f}  D594G hets {b_f:+.2f}/{b_s:+.2f}  T9 hets {t_f:+.2f}/{t_s:+.2f} | R {b.x[0]:.3f} W {b.x[1]:.2f} | BRAF+T9 rms {np.sqrt(np.mean(cr**2)):.2f} worst {np.abs(cr).max():.2f} min | BRCA1 rms {np.sqrt(np.mean(gg**2)):.0f} s | 43.5/44.5 C: {np.round(on[0]).astype(int).tolist()} {np.round(on[1]).astype(int).tolist()} (obs [2,17,44] [10,48,98])")
