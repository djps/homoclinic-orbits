#!/usr/bin/env python3
"""Bifurcation diagram of the energy-momentum map F=(H,m3,I2) on one symplectic leaf.
Leaf: that of the focus-focus helix p=-0.3, r=0.8, w=(0.3,0,0.9) (K=1, K3=3/4).
Needs branches_by_rod.npy and slice_pts.npy (from branch2.py and image_check.py)."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from leaf import *
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#555", "xtick.color": "#555", "ytick.color": "#555"})
BR = np.load("branches_by_rod.npy", allow_pickle=True)
FF, EE = "#257de0", "#f47230"
def Fz(z): return F(helix(z[0], z[1], [z[2], 0, z[3]]))
def Pmin(Fv):
    c = Pcoef_from(Fv, C); xs = [r.real for r in np.roots(np.polyder(c)) if abs(r.imag) < 1e-9]
    return min(np.polyval(c, x) for x in xs)
fig, ax = plt.subplots(1, 3, figsize=(10.5, 3.4), constrained_layout=True)

# (a) helix families in the (p, r) plane
pp = np.linspace(-2.5, 2.5, 200); ax[0].plot(pp, pp**2, color="#999", lw=1, ls="--")
ax[0].text(1.55, 1.55**2+0.35, r"$p^2=r$", color="#777", fontsize=8)
for k, b in enumerate(BR):
    b = np.array(b, float); ff = b[:, 0]**2 < b[:, 1]
    ax[0].plot(b[ff, 0], b[ff, 1], color=FF, lw=2, label="focus-focus" if k == 0 else None)
    ax[0].plot(b[~ff, 0], b[~ff, 1], color=EE, lw=2, label="elliptic-elliptic" if k == 0 else None)
    ax[0].plot(b[0, 0], b[0, 1], "o", color="#222", ms=5)
    i = np.where(np.diff(ff.astype(int)) != 0)[0][0]; ax[0].plot(b[i, 0], b[i, 1], "s", color="#222", ms=5)
    ax[0].annotate("rod %d" % (k+1), (b[0, 0], b[0, 1]), (b[0, 0]+0.25, b[0, 1]-0.35), fontsize=8, color="#444")
ax[0].plot([], [], "s", color="#222", ms=5, label="Hamiltonian-Hopf")
ax[0].plot(-0.3, 0.8, "x", color="#222", ms=7, mew=1.5)
ax[0].set(xlim=(-2.5, 2.5), ylim=(0, 6), xlabel=r"$p$", ylabel=r"$r$")
ax[0].legend(frameon=False, fontsize=7.5, loc="upper left")
ax[0].set_title(r"(a) helices $q=\mu^2-2p\mu+r$", fontsize=8.5, loc="left")

# (b) the helix curves in the base, projected to (m3, H)
for k, b in enumerate(BR):
    b = np.array(b, float); Fs = np.array([Fz(z) for z in b]); ff = b[:, 0]**2 < b[:, 1]
    ax[1].plot(Fs[ff, 1], Fs[ff, 0], color=FF, lw=2)
    ax[1].plot(Fs[~ff, 1], Fs[~ff, 0], color=EE, lw=2)
    ax[1].plot(Fs[0, 1], Fs[0, 0], "o", color="#222", ms=5)
    i = np.where(np.diff(ff.astype(int)) != 0)[0][0]; ax[1].plot(Fs[i, 1], Fs[i, 0], "s", color="#222", ms=5)
fh = F(yh); ax[1].plot(fh[1], fh[0], "x", color="#222", ms=7, mew=1.5)
ax[1].axvline(1.5, color="#bbb", lw=0.8, ls=":")
ax[1].set(xlim=(-4.5, 3), ylim=(0, 14), xlabel=r"$m_3$", ylabel=r"$H$")
ax[1].set_title("(b) critical helices in the base", fontsize=8.5, loc="left")

# (c) slice m3 = 1.5 of the image {P >= 0}
m3s = 1.5; Hg = np.linspace(2.4, 3.6, 240); Ig = np.linspace(2.2, 3.6, 240)
Z = np.array([[Pmin(np.array([h, m3s, i])) for h in Hg] for i in Ig])
ax[2].contourf(Hg, Ig, (Z >= 0).astype(float), levels=[0.5, 1.5], colors=["#e6eef8"])
ax[2].contour(Hg, Ig, Z, levels=[0], colors="#222", linewidths=1.2)
for k, b in enumerate(BR):
    b = np.array(b, float); Fs = np.array([Fz(z) for z in b]); ff = b[:, 0]**2 < b[:, 1]
    s = Fs[:, 1] - m3s
    for j in np.where(np.diff(np.sign(s)) != 0)[0]:
        t = s[j]/(s[j]-s[j+1]); Fx = Fs[j] + t*(Fs[j+1]-Fs[j])
        ax[2].plot(Fx[0], Fx[2], "x" if ff[j] else "D", color=FF if ff[j] else EE, ms=7 if ff[j] else 4, mew=1.6)
ax[2].set(xlim=(2.4, 3.6), ylim=(2.2, 3.6), xlabel=r"$H$", ylabel=r"$I_2$")
ax[2].text(3.25, 2.4, "image", fontsize=8, color="#444"); ax[2].text(2.5, 3.4, "not attained", fontsize=8, color="#444")
ax[2].set_title(r"(c) slice $m_3=1.5$ (zoom): image $=\{P\geq0\}$", fontsize=8.5, loc="left")
fig.savefig("bifdiag-fig.pdf"); fig.savefig("bifdiag-fig.png", dpi=150)
print("wrote bifdiag-fig.pdf")
