"""Follow one rod branch below the scan's eps_min to test the cascade spacing (todo task 2).
Usage: python3 cascade_extend.py lam eps0 n eps_end   (branch with pulse label n in comp2_lam<lam>_eps<eps0>.json)
Output: ../data/cascade_lam<lam>_n<n>.json"""
import json, os, sys
import numpy as np
from rod_multipulse import track, HERE

lam, e0, n, e_end = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
B = [b for b in json.load(open(os.path.join(HERE, "..", "data", "comp2_lam%g_eps%g.json" % (lam, e0)))) if b["n"] == n][0]
e, T, a, g = B["br"][-1]
EPS = np.geomspace(e, e_end, int(round(np.log10(e/e_end)*30)) + 1)
ext = track((T, a, EPS, lam, 400.0))
out = dict(lam=lam, eps0=e0, n=n, br=B["br"] + ext["br"][1:], zeros=B["zeros"] + ext["zeros"])
json.dump(out, open(os.path.join(HERE, "..", "data", "cascade_lam%g_n%d.json" % (lam, n)), "w"))
print("tracked to eps=%.2e T=%.2f" % tuple(ext["br"][-1][:2]))
for z in out["zeros"]:
    print("ZERO eps=%.6g T=%.4f res=%.0e %d-pulse" % (z[2], z[0], z[3], z[4]))
