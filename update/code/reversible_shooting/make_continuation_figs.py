#!/usr/bin/env python3
"""
Figures for todo tasks 2 and 3.

rod-curves (task 2), straight rod (m = 1), perturbation Rod(eps):
  (a) curves of N-pulse homoclinic orbits in the (lambda, eps) plane, labelled by pulse number;
      dots: zeros found by the scans; crosses: extrapolated end points lambda_0 on eps = 0
  (b) T against log(1/eps) along each curve
  (c) cascade: the splitting g along the branch tracked below eps = 1e-4 (cascade_extend.py)
  (d) cascade: log10 eps_k of successive zeros on that branch against k
helix-folds (task 3), rod (1, 1, 0.3):
  (a) det of the shooting Jacobian (delta, T, a) against the helix amplitude, eps = 0.05: the folds
  (b) fold amplitude a*/eps against eps for the 1-, 3-, 5-, 7-pulse families
  (c) homotopy (m, lambda) = (1 + 0.7 t, 0.3 - 0.1 t): T against t for the primary pair
  (d) transversality sigma_min along the amplitude families, eps = 0.05
Reads ../data/{rod_curves, cascade_lam*, helix_fold_eps*, helix_homotopy}.json
Output: ../img/rod-curves.{png,pdf}, ../img/helix-folds.{png,pdf}
"""
import glob, json, os
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
DATA, IMG = os.path.join(HERE, "..", "data"), os.path.join(HERE, "..", "img")
PAL = ["#257de0", "#f47230", "#00b894", "#e24d8b", "#d28e05", "#7a5af8", "#0aa5b8", "#8c8c8c"]


def tidy(ax):
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)


def rod_curves():
    C = json.load(open(os.path.join(DATA, "rod_curves.json")))
    pulses = sorted({c["pulses"] for c in C})
    # one viridis level per pulse number N = Nmin..Nmax, shared by all four panels
    nmin, nmax = pulses[0], pulses[-1]
    cmap = plt.get_cmap("viridis", nmax - nmin + 1)
    norm = matplotlib.colors.BoundaryNorm(np.arange(nmin - 0.5, nmax + 1.5), cmap.N)
    col = lambda p: cmap(norm(p))
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.4))
    for c in C:
        X = np.array(c["x"])
        ax[0, 0].plot(X[:, 3], X[:, 2], color=col(c["pulses"]), lw=1.3)
        # hollow: zeros whose continuation failed at the first step (no curve through them)
        mfc = "none" if len(X) <= 3 else col(c["pulses"])
        ax[0, 0].plot(c["start"][3], c["start"][2], "o", color=col(c["pulses"]), mfc=mfc, ms=3.5)
        for z in c.get("also_from", []):
            ax[0, 0].plot(z[3], z[2], "o", color=col(c["pulses"]), ms=3.5)
        for l0 in c["lambda0"]:
            ax[0, 0].plot(l0["lambda0"], 3e-4, "x", color=col(c["pulses"]), ms=6)
        for f in c["folds"]:
            ax[0, 0].plot(f[3], f[2], "s", mfc="none", color=col(c["pulses"]), ms=6)
        ax[0, 1].plot(np.log(1/X[:, 2]), X[:, 0], color=col(c["pulses"]), lw=1.3)
    ax[0, 0].set(yscale="log", xlabel=r"$\bar\lambda$", ylabel=r"$\varepsilon$")
    for a in ax[0]:
        cb = fig.colorbar(matplotlib.cm.ScalarMappable(norm=norm, cmap=cmap), ax=a, pad=0.02, aspect=30)
        cb.set_ticks(range(nmin, nmax + 1))
        cb.minorticks_off()
        cb.set_label(r"pulse number $N$")
        cb.ax.tick_params(labelsize=6.5)
    ax[0, 0].set_title(r"(a) $N$-pulse homoclinic orbits of the straight rod, $m=1$ (x: $\lambda_0$, squares: folds)",
                       fontsize=9.5, loc="left")
    ax[0, 1].set(xlabel=r"$\log(1/\varepsilon)$", ylabel=r"$T$ (half orbit)")
    ax[0, 1].set_title(r"(b) $T$ along each curve", fontsize=9.5, loc="left")
    for f in sorted(glob.glob(os.path.join(DATA, "cascade_lam*_n*.json"))):
        D = json.load(open(f))
        br = np.array(D["br"])
        ax[1, 0].plot(br[:, 0], abs(br[:, 3]), color="k", lw=1.2,
                      label=r"$\bar\lambda=%g$, branch %d" % (D["lam"], D["n"]))
        Z = sorted([z for z in D["zeros"] if z[3] < 1e-9], key=lambda z: -z[2])
        for z in Z:
            ax[1, 0].axvline(z[2], color=col(z[4]), lw=1.0, ls=":")
            # the same zeros in (a) and (b): diamonds, black edge
            kw = dict(marker="D", ms=6, mfc=col(z[4]), mec="k", mew=0.8, ls="none", zorder=5)
            ax[0, 0].plot(D["lam"], z[2], **kw)
            ax[0, 1].plot(np.log(1/z[2]), z[0], **kw)
            ax[1, 0].text(z[2], 0.02, r"$N=%d$" % z[4], color=col(z[4]), rotation=90, fontsize=8,
                          ha="right", va="bottom", transform=ax[1, 0].get_xaxis_transform())
        # successive zeros with the same pulse number below the first
        by = {}
        for z in Z:
            by.setdefault(z[4], []).append(z[2])
        for k, (p, es) in enumerate(sorted(by.items())):
            if len(es) >= 2:
                le = np.log10(es)
                ax[1, 1].plot(range(1, len(es) + 1), le, "o-", color=col(p), lw=1.2,
                              label=r"%d-pulse zeros, $\Delta\log_{10}\varepsilon$ = %s"
                                    % (p, ", ".join("%.2f" % d for d in -np.diff(le))))
    for a in ax[0]:
        a.plot([], [], marker="D", ms=6, mfc="0.7", mec="k", mew=0.8, ls="none", label="zeros of (c)")
        a.legend(frameon=False, fontsize=8, loc="lower right")
    ax[1, 0].set(xscale="log", yscale="log", xlabel=r"$\varepsilon$", ylabel=r"$|g|$ (third condition)")
    ax[1, 0].legend(frameon=False, fontsize=8)
    ax[1, 0].set_title(r"(c) splitting along one branch; dotted: zeros, coloured by $N$", fontsize=9.5, loc="left")
    ax[1, 1].set(xlabel=r"$k$", ylabel=r"$\log_{10}\varepsilon_k$")
    ax[1, 1].legend(frameon=False, fontsize=8)
    ax[1, 1].set_title("(d) cascade: successive zeros on that branch", fontsize=9.5, loc="left")
    for a in ax.flat:
        tidy(a)
    fig.tight_layout()
    fig.savefig(os.path.join(IMG, "rod-curves.png"), dpi=170)
    fig.savefig(os.path.join(IMG, "rod-curves.pdf"))


def helix_folds():
    import helix_continuation as H
    fig, ax = plt.subplots(2, 2, figsize=(12, 8.4))
    names = ["1-pulse A", "3-pulse", "5-pulse", "7-pulse"]
    for f in sorted(glob.glob(os.path.join(DATA, "helix_fold_eps*.json"))):
        for r in json.load(open(f)):
            if "error" in r or r["eps"] != 0.05:
                continue
            X = np.array(r["x"])
            amp = np.array([H.amp(r["eps"], w) for w in X[:, 3]])
            c = PAL[names.index(r["name"])]
            ax[0, 0].plot(amp, np.array(r["det"]), color=c, lw=1.3, label=r["name"].replace(" A", ""))
            for fo in r["folds"]:
                ax[0, 0].axvline(fo["amp"], color=c, lw=0.7, ls=":")
            sg = np.array(r["sigma"])
            ax[1, 1].plot([H.amp(r["eps"], w) for w in sg[:, 0]], sg[:, 1], "o-", ms=2.5, color=c, lw=1.1,
                          label=r["name"].replace(" A", ""))
    ax[0, 0].axhline(0, color="0.5", lw=0.6)
    ax[0, 0].set(xscale="log", xlabel="helix amplitude (distance from the rod)",
                 ylabel=r"$\det D_{(\delta,T,a)}G$")
    ax[0, 0].legend(frameon=False, fontsize=8)
    ax[0, 0].set_title(r"(a) continuation in the amplitude, $\varepsilon=0.05$: folds (dotted)", fontsize=9.5,
                       loc="left")
    for k, n in enumerate(names):
        pts = []
        for f in sorted(glob.glob(os.path.join(DATA, "helix_fold_eps*.json"))):
            for r in json.load(open(f)):
                if r["name"] == n and "error" not in r and r["folds"]:
                    pts.append((r["eps"], min(fo["amp"] for fo in r["folds"])/r["eps"]))
        if pts:
            pts = np.array(sorted(pts))
            ax[0, 1].plot(pts[:, 0], pts[:, 1], "o-", color=PAL[k], lw=1.3, label=n.replace(" A", ""))
    ax[0, 1].axhline(0.43, color="0.5", lw=0.7, ls="--")
    ax[0, 1].set(xscale="log", xlabel=r"$\varepsilon$", ylabel=r"$a^*/\varepsilon$")
    ax[0, 1].legend(frameon=False, fontsize=8)
    ax[0, 1].set_title(r"(b) fold amplitude (dashed: primary $a^*\approx0.43\varepsilon$)", fontsize=9.5, loc="left")
    p = os.path.join(DATA, "helix_homotopy.json")
    if os.path.exists(p):
        for k, r in enumerate(json.load(open(p))):
            L = np.array(r["legs"][0]["x"])
            ax[1, 0].plot(L[:, 3], L[:, 1], color=PAL[k], lw=1.4, label=r["name"])
    ax[1, 0].set(xlabel=r"$t$:  $(m,\bar\lambda) = (1+0.7t,\ 0.3-0.1t)$", ylabel=r"$T$")
    ax[1, 0].legend(frameon=False, fontsize=8)
    ax[1, 0].set_title(r"(c) primary pair from $(1,0.3)$ to $(1.7,0.2)$, $\varepsilon=0.05$, amplitude 0.1",
                       fontsize=9.5, loc="left")
    ax[1, 1].set(xscale="log", yscale="log", xlabel="helix amplitude", ylabel=r"$\sigma_{\min}$")
    ax[1, 1].legend(frameon=False, fontsize=8)
    ax[1, 1].set_title(r"(d) transversality along the families, $\varepsilon=0.05$", fontsize=9.5, loc="left")
    for a in ax.flat:
        tidy(a)
    fig.tight_layout()
    fig.savefig(os.path.join(IMG, "helix-folds.png"), dpi=170)
    fig.savefig(os.path.join(IMG, "helix-folds.pdf"))


if __name__ == "__main__":
    import sys
    which = sys.argv[1:] or ["rod", "helix"]
    if "rod" in which:
        rod_curves()
    if "helix" in which:
        helix_folds()
