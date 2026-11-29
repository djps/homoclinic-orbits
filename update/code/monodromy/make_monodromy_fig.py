#!/usr/bin/env python3
"""Figure for the monodromy computation (data: hist_eps0.01.npy from monodromy.py).
(a) image of the loop in the base (offsets of H and I2 from the focus-focus helix value);
(b) the two lattice vectors b1, b2 (their T and s components) continued around the loop."""
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import loop as L
from flows import integrals
plt.rcParams.update({"font.size": 8.5, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.edgecolor": "#555", "xtick.color": "#555", "ytick.color": "#555"})
eps = 1e-2
H = np.load("hist_eps0.01.npy")                       # (N+1, 2, 3)
phi = np.linspace(0, 2*np.pi, H.shape[0])
ph = np.linspace(0, 2*np.pi, 97)
F = np.array([integrals(L.loop_point(p, eps)) - integrals(L.yh) for p in ph])/eps**2
fig, ax = plt.subplots(1, 2, figsize=(8.4, 3.2), constrained_layout=True)
ax[0].plot(F[:, 0], F[:, 2], color="#257de0", lw=2)
ax[0].plot(0, 0, "x", color="#222", ms=8, mew=1.8)
ax[0].annotate("focus-focus value", (0, 0), (0.08, -0.1), fontsize=8, color="#444")
ax[0].set(xlabel=r"$(H-H_*)/\varepsilon^2$", ylabel=r"$(I_2-I_{2*})/\varepsilon^2$")
ax[0].set_title(r"(a) loop in the base, $\varepsilon=10^{-2}$", fontsize=8.5, loc="left")
for j, (c, lab) in enumerate([("#257de0", r"$b_1$"), ("#f47230", r"$b_2$")]):
    ax[1].plot(phi, H[:, j, 0], color=c, lw=2, label=lab + r": $T$")
    ax[1].plot(phi, H[:, j, 1], color=c, lw=1.2, ls="--", label=lab + r": $s$")
ax[1].set(xlabel=r"loop parameter $\phi$", ylabel="lattice vector components",
          xticks=[0, np.pi, 2*np.pi], xticklabels=["0", r"$\pi$", r"$2\pi$"])
ax[1].legend(frameon=False, fontsize=7.5, ncol=2)
ax[1].grid(color="#eee", lw=0.6)
ax[1].set_title(r"(b) $b_2\mapsto b_2+b_1$, $b_1$ returns", fontsize=8.5, loc="left")
fig.savefig("monodromy.pdf"); fig.savefig("monodromy.png", dpi=150)
print("wrote monodromy.pdf")
