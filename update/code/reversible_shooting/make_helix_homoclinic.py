#!/usr/bin/env python3
"""Reversible homoclinic orbits to a small focus-focus helix of the extensible rod.
Rod (m3,n3,B3) = (1,1,0.3), i.e. (m, lambda) = (1, 0.3), nu = 1/3; helix amplitude 0.1;
extensibility 1/K_a = eps, shear 1/J = 2 eps.  Output: ../img/helix-homoclinic.pdf"""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import json
import reversible_shooting as R

COL = ["#257de0", "#f47230", "#00b894"]
y0 = R.small_helix(1, 1, 0.3, 0.1)
EPS = [0.0, 0.01, 0.02, 0.05, 0.1]

def shooter(e, y=y0, rel=True):
    rod = R.Rod(e)
    if rel:
        yh, c = R.relative_equilibrium(rod, y)
        return R.Shooter(rod, yh, c)
    return R.Shooter(rod, y, 0.0)

import os
HERE = os.path.dirname(os.path.abspath(__file__))
DATA, IMG = os.path.join(HERE, "..", "data"), os.path.join(HERE, "..", "img")
CACHE = os.path.join(HERE, "helix_homoclinic_data.npz")
if os.path.exists(CACHE):
    d = np.load(CACHE, allow_pickle=True);
    prof = d["prof"].item();
    tr = d["tr"];
    miss = d["miss"]
else:
    # (a) one-, three- and seven-pulse orbits at eps = 0.05
    S = shooter(0.05)
    orbits = {"1-pulse": [0.57958, 19.9660, 1.6194], "3-pulse": [2.54681, 28.4467, 0.0445],
              "7-pulse": [1.31604, 44.8861, 2.5906]}
    prof = {}
    for k, z in orbits.items():
        z, r, sv = S.solve(z);
        prof[k] = R.pulses(S, z);
        print(k, z, "res %.1e" % r)
    # (b) transversality of the primary orbit and miss of the straight rod
    z = [0.720812, 19.390171, -1.156548];
    tr = []
    for e in EPS:
        s = shooter(e);
        z, r, sv = s.solve(z);
        tr.append(R.transversality(s, z)[-1])
    rod0 = np.array([0, 0, 1, 0, 0, 1, 0, 0, 0.3]);
    miss = []
    for e in EPS:
        s = shooter(e, rod0, rel=False)
        g = s.guesses(np.linspace(0, np.pi, 7)[:-1], 2*np.log(1/s.d0)/s.lam.real)
        x, a3 = R.thesis_two_condition(s, *g[0][1:])
        assert max(abs(a3[:2])) < 1e-9 and x[1] > 5, (e, x, a3)
        z3, mn = R.straight_rod_miss(s, [x[0], x[1], g[0][3]])
        miss.append(mn);
        print(e, "two-condition third %.2e, least-squares min %.2e" % (abs(a3[2]), mn))
    print("transversality", np.round(tr, 5));
    print("rod third condition", miss)


    np.savez(CACHE, prof=np.array(prof, dtype=object), tr=tr, miss=miss)

fig, ax = plt.subplots(1, 2, figsize=(11, 3.8), gridspec_kw=dict(width_ratios=[1.6, 1]))
for c, (k, (t, D)) in zip(COL, prof.items()):
    ax[0].plot(t, D, color=c, lw=1.6, label=k)
ax[0].set(xlabel=r"$s$", ylabel="distance from the helix orbit", yscale="log", ylim=(1e-7, 5))
ax[0].legend(frameon=False, fontsize=8, loc="lower center")
ax[0].set_title(r"(a) reversible homoclinic orbits to a small helix, $\varepsilon=0.05$", fontsize=9.5, loc="left")
ax[1].plot(EPS, tr, "o-", color=COL[0], lw=1.6, label=r"helix: $\sigma_{\min}$ (transversality)")
br = np.array(json.load(open(os.path.join(DATA, "comp2_eps0.1.json")))[0]["br"])   # primary rod branch
ax[1].plot(br[:, 0], abs(br[:, 3]), "-", color=COL[1], lw=1.6, label=r"straight rod: splitting $|g|$")
ax[1].set(xlabel=r"$\varepsilon$", ylabel="magnitude")
ax[1].legend(frameon=False, fontsize=8, loc="upper left")
ax[1].set_title(r"(b) against $\varepsilon$", fontsize=9.5, loc="left")
for a in ax:
    for s_ in ("top", "right"): a.spines[s_].set_visible(False)
fig.tight_layout();
fig.savefig(os.path.join(IMG, "helix-homoclinic.pdf"))
