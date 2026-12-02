#!/usr/bin/env python3
"""
Multi-pulse homoclinic orbits and the straight rod, (m, lambda) = (1, 0.3), nu = 1/3.
(a) primary helix homoclinic orbits (pair A, B) continued in the helix amplitude: the
    shooting Jacobian's smallest singular value vanishes at a fold where A and B annihilate;
(b) fold amplitude a* and the straight rod's splitting g, against eps;
(c) the curve of 3-pulse homoclinic orbits of the straight rod in the (lambda, eps) plane;
(d) centreline of the 3-pulse rod orbit at (lambda, eps) = (0.3, 0.016927).
Reads ../data/*.json (helix_amplitude.py, rod_multipulse.py, rod_multipulse_curve.py).
Output: ../img/rod-multipulse.pdf and .png
"""

import json, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import root
from scipy.spatial.transform import Rotation
import reversible_shooting as R
import os
HERE = os.path.dirname(os.path.abspath(__file__))
DATA, IMG = os.path.join(HERE, "..", "data"), os.path.join(HERE, "..", "img")

COL = {0.01: "#257de0", 0.02: "#00b894", 0.05: "#f2a600", 0.1: "#f47230"}
fig = plt.figure(figsize=(12, 8.2))

# (a) continuation in amplitude
ax = fig.add_subplot(2, 2, 1)
astar = []
for e, c in COL.items():
    d = json.load(open(os.path.join(DATA, "comp1_eps%g.json" % e)))
    for k, ls in (("A", "-"), ("B", "--")):
        r = np.array(d[k])
        ax.plot(r[:, 1], r[:, -1], ls, color=c, lw=1.5,
                                    label=r"$\varepsilon=%g$" % e if k == "A" else None)
    astar.append((e, min(np.array(d["A"])[-1, 1], np.array(d["B"])[-1, 1])))
ax.set(xscale="log", xlabel="helix amplitude (distance from the rod)",
       ylabel=r"smallest singular value of $DG$")
ax.legend(frameon=False, fontsize=8)
ax.set_title("(a) primary helix orbits A (solid), B (dashed): fold", fontsize=9.5, loc="left")

# (b) fold amplitude and rod splitting
ax = fig.add_subplot(2, 2, 2)
br = np.array(json.load(open(os.path.join(DATA, "comp2_eps0.1.json")))[0]["br"])
astar = np.array(astar)
ax.loglog(br[:, 0], abs(br[:, 3]), color="#6a4ce2", lw=1.8, label=r"rod splitting $|g|$ (primary)")
ax.loglog(astar[:, 0], astar[:, 1], "o", color="#ec4647", ms=6, label=r"fold amplitude $a^*$")
ee = np.geomspace(0.004, 0.1, 10)
ax.loglog(ee, 0.193*ee, ":", color="0.4", lw=1)
ax.loglog(ee, 0.43*ee, ":", color="0.4", lw=1)
ax.text(0.03, 0.193*0.03*0.55, r"$0.193\,\varepsilon$", fontsize=8, color="0.3")
ax.text(0.012, 0.43*0.012*1.6, r"$0.43\,\varepsilon$", fontsize=8, color="0.3")
ax.set(xlabel=r"$\varepsilon$", ylabel="size")
ax.legend(frameon=False, fontsize=8)
ax.set_title(r"(b) $a^*\approx2.2\,|g|$: helix orbits exist down to the rod's splitting", fontsize=9.5, loc="left")

# (c) codimension-one curve of 3-pulse rod orbits
ax = fig.add_subplot(2, 2, 3)
cv = np.array(sorted(json.load(open(os.path.join(DATA, "curve3.json")))))
ax.plot(cv[:, 0], cv[:, 3], "-", color="#257de0", lw=1.8, label="3-pulse rod orbits")
ax.plot([0.3], [0.094114], "s", color="#f47230", ms=6, label=r"5-pulse rod orbit ($\bar\lambda=0.3$)")
ax.plot([0.3], [0.016927], "o", color="#257de0", ms=6)
ax.axvline(0.3, color="0.8", lw=0.8, zorder=0)
ax.set(xlabel=r"$\bar\lambda$", ylabel=r"$\varepsilon$", ylim=(0, 0.1))
ax.legend(frameon=False, fontsize=8, loc="lower right")
ax.set_title(r"(c) reversible multi-pulse homoclinic orbits of the straight rod ($m=1$)", fontsize=9.5, loc="left")

# (d) centreline of the 3-pulse rod orbit
rod0 = np.array([0, 0, 1, 0, 0, 1, 0, 0, 0.3])

def S_(e):
    return R.Shooter(R.Rod(e), rod0, 0.0, phase_ref=3)

s = root(lambda z: S_(z[2]).residual([0.0, z[0], z[1]]), [32.5502, -1.6489, 0.016927], method="hybr",
         options=dict(xtol=1e-13))
T, a, e = s.x
S = S_(e)
rod = S.rod

def f(t, Y):
    y = Y[:9]
    Rm = Y[9:18].reshape(3, 3)
    m, n = y[:3], y[3:6]
    u = np.array([m[0]/rod.K, m[1]/rod.K, m[2]/rod.K3])
    g = np.array([rod.iJ*n[0], rod.iJ*n[1], 1 + rod.iKa*n[2]])
    uh = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
    return np.concatenate([rod.rhs(t, y), (Rm@uh).ravel(), Rm@g])

ts = np.linspace(0, 2*T, 4000)
sol = solve_ivp(f, [0, 2*T], np.concatenate([S.start(0.0), np.eye(3).ravel(), np.zeros(3)]),
                t_eval=ts, method="DOP853", rtol=1e-11, atol=1e-12)
r = sol.y[18:].T
r[:, :2] -= r[0, :2]
z = r[:, 2] - r[0, 2]
Rr = np.ceil(np.abs(r[:, :2]).max()*2)/2
ax = fig.add_subplot(2, 2, 4, projection="3d")
ax.plot(z, r[:, 0], r[:, 1], color="#257de0", lw=1.2)
ax.plot([0, z.max(), z.max(), 0, 0], [-Rr, -Rr, Rr, Rr, -Rr], [-Rr]*5, color="0.35", lw=0.7)
ax.set_xlim(0, z.max())
ax.set_ylim(-Rr, Rr)
ax.set_zlim(-Rr, Rr)
ax.set_box_aspect((3.0, 1.0, 1.0), zoom=1.15)
ax.view_init(elev=35, azim=-116)
ax.set_yticks([-Rr, 0, Rr])
ax.set_zticks([-Rr, 0, Rr])
ax.tick_params(labelsize=7, pad=0)
ax.set_xlabel(r"$z$")
ax.set_ylabel(r"$x$")
ax.set_zlabel(r"$y$")
for p in (ax.xaxis, ax.yaxis, ax.zaxis):
    p.pane.fill = False
    p.pane.set_edgecolor("none")
ax.grid(False)
ax.set_title(r"(d) 3-pulse rod orbit, $\bar\lambda=0.3$, $\varepsilon=%.5f$, $T=%.2f$" % (e, T), fontsize=9.5, y=0.95)
for a_ in fig.axes[:3]:
    for sp in ("top", "right"): a_.spines[sp].set_visible(False)
fig.tight_layout()
fig.savefig(os.path.join(IMG, "rod-multipulse.pdf"))
fig.savefig(os.path.join(IMG, "rod-multipulse.png"), dpi=180)
print("3-pulse rod orbit:", s.x, "res", np.abs(s.fun).max())
