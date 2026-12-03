"""Plot the spectrum curves written by spectrum.auto (spectrum_curves.dat) -> update/code/img/spectrum_curves.{png,pdf}."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
IMG = os.path.join(HERE, "..", "..", "img")
d = np.loadtxt(os.path.join(HERE, "spectrum_curves.dat"))
fig, ax = plt.subplots(figsize=(5, 4))
for k in np.unique(d[:, 0]):
    b = d[d[:, 0] == k]
    ax.plot(b[:, 1], b[:, 2], "k-", lw=1)
ax.plot([1 / 9], [np.sqrt(3)], "ro", ms=4, label=r"cusp $(1/9,\sqrt{3})$: all $\mu=-1$")
ax.text(0.03, 2.1, "all multipliers\non $|\\mu|=1$", fontsize=8)
ax.set_xlim(0, 0.2); ax.set_ylim(1.5, 4)
ax.set_xlabel(r"$\lambda$"); ax.set_ylabel(r"$m$"); ax.legend(fontsize=8)
ax.set_title(r"Krein collisions: disc$\,q = 0$ ($\nu = 1/3$)", fontsize=9)
fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(IMG, "spectrum_curves." + ext))
