#!/usr/bin/env python3
"""Todo task 5: the focus-focus helix arc on a grid of symplectic leaves.

A leaf is labelled by its aligned straight rod (m3, n3, B3) = (m, 1, lambda m) (K = 1, K3 = 3/4), so
lambda = B3/(m3 n3) as in the thesis variables; its Casimirs are C = casimirs(rod).  The rod is
focus-focus when the cubic  K mu^3 + m3 mu^2 + n3 mu + B3  has a complex pair (Delta < 0).

On a leaf, the helices helix(p, r, w), w = (w1, 0, w3) (leaf.py), with the three Casimir conditions form
curves in (p, r, w1, w3).  The focus-focus arc starts at the rod (w1 = 0, p + i sqrt(r - p^2) the complex
root) and is continued in w1 > 0 by pseudo-arclength until either
  - 'HH'   : p^2 - r changes sign (the helix's pair of complex roots meets: Hamiltonian-Hopf helix), or
  - 'anti' : w1 returns to 0 at the anti-aligned rod (B3 < 0), or
  - 'rod'  : w1 returns to 0 at the aligned rod itself (should not happen), or
  - 'open' : |z| grows beyond ZMAX / no end within NMAX steps.

Usage:
  python3 leaves.py grid               scan the (lambda, m) grid       -> ../data/leaves_grid.json
  python3 leaves.py switch             switching curve by bisection    -> ../data/leaves_switch.json
  python3 leaves.py plot               ../img/leaves_switching.{png,pdf}
  python3 leaves.py one LAMBDA M       a single leaf (verbose)
"""
import json, os, sys
import numpy as np
from concurrent.futures import ProcessPoolExecutor

K, K3 = 1.0, 0.75
E3 = np.array([0, 0, 1.0])
HERE = os.path.dirname(os.path.abspath(__file__))
DATA, IMG = os.path.join(HERE, "..", "data"), os.path.join(HERE, "..", "img")
ZMAX, NMAX = 60.0, 20000
CUSP = (1/9, np.sqrt(3))


def helix(p, r, w):
    w = np.asarray(w, float)
    return np.concatenate([w - 2*K*p*E3, K*r*E3 - 2*p*w, r*w])


def casimirs(y):
    m, n, B = y[:3], y[3:6], y[6:]
    return np.array([0.5*n@n + m@B, B@n, B@B])


def rod(lam, m):
    return np.array([0, 0, m, 0, 0, 1.0, 0, 0, lam*m])


def Delta(m3, n3, B3):
    return m3**2*n3**2 - 4*K*n3**3 - 4*m3**3*B3 - 27*K**2*B3**2 + 18*K*m3*n3*B3


class Leaf:
    def __init__(self, lam, m):
        self.lam, self.m = lam, m
        self.y0 = rod(lam, m)
        self.C = casimirs(self.y0)

    def G(self, z):
        p, r, w1, w3 = z
        return casimirs(helix(p, r, [w1, 0, w3])) - self.C

    def JG(self, z, h=1e-7):
        return np.column_stack([(self.G(z + h*e) - self.G(z - h*e))/(2*h) for e in np.eye(4)])

    def tangent(self, z, prev=None):
        t = np.linalg.svd(self.JG(z))[2][-1]
        if prev is not None and t@prev < 0:
            t = -t
        return t

    def start(self, w1=1e-7):
        """Helix of amplitude w1 on the arc from the rod (Newton at fixed w1).  w1 must be tiny: for small m
        the arc leaves the rod almost parallel to p (p - p0 ~ 7e5 w1^2 at (0.1, 0.07)), so a start at
        w1 = 1e-3 can already lie beyond the HH point."""
        m3, n3, B3 = self.y0[2], self.y0[5], self.y0[8]
        rts = np.roots([K, m3, n3, B3])
        nu0 = rts[np.argmin(abs(rts.imag))].real
        cp = rts[np.argmax(rts.imag)]
        z = np.array([cp.real, abs(cp)**2, w1, -K*nu0])
        for _ in range(50):
            J = self.JG(z)[:, [0, 1, 3]]
            dz = np.linalg.solve(J, -self.G(z))
            z[[0, 1, 3]] += dz
            if np.linalg.norm(dz) < 1e-14:
                break
        return z

    def arc(self, ds=0.005, keep=False):
        z = self.start()
        t = self.tangent(z)
        if t[2] < 0:
            t = -t
        pts = [z.copy()] if keep else None
        disc0 = z[0]**2 - z[1]
        h = ds
        for k in range(NMAX):
            zp = z + h*t
            ok = False
            for _ in range(15):
                A = np.vstack([self.JG(zp), t])
                b = np.concatenate([self.G(zp), [(zp - z)@t - h]])
                dz = np.linalg.solve(A, -b)
                zp = zp + dz
                if np.linalg.norm(dz) < 1e-12:
                    ok = True
                    break
            if not ok:
                h /= 2
                if h < 1e-7:
                    return self._end("open", z, k, pts, "step failure")
                continue
            tn = self.tangent(zp, t)
            z, t = zp, tn
            h = min(2*h, ds*4) if h < ds*4 else h
            if keep:
                pts.append(z.copy())
            disc = z[0]**2 - z[1]
            if np.sign(disc) != np.sign(disc0):
                return self._end("HH", self._refine_hh(z - h*t, z), k, pts)
            if z[2] <= 0:
                y = helix(z[0], z[1], [0, 0, z[3]])
                kind = "anti" if y[8] < 0 else "rod"
                return self._end(kind, z, k, pts)
            if np.abs(z).max() > ZMAX:
                return self._end("open", z, k, pts, "|z| > ZMAX")
        return self._end("open", z, NMAX, pts, "NMAX")

    def _refine_hh(self, za, zb):
        """Bisection on the segment (projected back to the curve) for p^2 = r."""
        f = lambda z: z[0]**2 - z[1]
        for _ in range(60):
            zm = (za + zb)/2
            for _ in range(10):        # back onto the curve, keeping w1
                J = self.JG(zm)[:, [0, 1, 3]]
                zm[[0, 1, 3]] += np.linalg.lstsq(J, -self.G(zm), rcond=None)[0]
            if np.sign(f(zm)) == np.sign(f(za)):
                za = zm
            else:
                zb = zm
        return (za + zb)/2

    def _end(self, kind, z, k, pts, note=""):
        out = dict(lam=self.lam, m=self.m, end=kind, z=[float(v) for v in z], steps=k, note=note,
                   w1_max=None)
        if pts is not None:
            out["path"] = np.array(pts).tolist()
        return out


def classify(args):
    lam, m = args
    m3, n3, B3 = m, 1.0, lam*m
    if Delta(m3, n3, B3) >= 0:
        return dict(lam=lam, m=m, end="not focus-focus")
    return Leaf(lam, m).arc()


def grid():
    lams = np.round(np.linspace(0.02, 0.6, 30), 4)
    ms = np.round(np.linspace(0.2, 3.0, 29), 4)
    tasks = [(float(l), float(m)) for l in lams for m in ms]
    with ProcessPoolExecutor(12) as ex:
        res = list(ex.map(classify, tasks, chunksize=4))
    json.dump(res, open(os.path.join(DATA, "leaves_grid.json"), "w"))
    from collections import Counter
    print(Counter(r["end"] for r in res))
    for l in lams:
        row = "".join({"HH": "H", "anti": "a", "rod": "r", "open": "?", "not focus-focus": "."}[r["end"]]
                      for r in res if r["lam"] == l)
        print("lambda %.3f  %s" % (l, row))
    print("m from %.2f to %.2f left to right" % (ms[0], ms[-1]))


def switch_at(lam, lo=None, hi=None, tol=1e-6):
    """Bisection in m for the change of the arc's end type at fixed lambda.  Returns None if the scan
    over m has no change between two focus-focus leaves."""
    ms = np.linspace(0.05, 3.5, 70)
    kinds = [classify((lam, m))["end"] for m in ms]
    out = []
    for a, b, ka, kb in zip(ms[:-1], ms[1:], kinds[:-1], kinds[1:]):
        if ka != kb and "not focus-focus" not in (ka, kb):
            while b - a > tol:
                c = (a + b)/2
                kc = classify((lam, c))["end"]
                if kc == ka:
                    a = c
                else:
                    b = c
            ms_ = (a + b)/2
            # a true switch has focus-focus leaves on both sides; for lambda < 1/9 the bisection instead
            # stops on the edge Delta = 0 of the non-focus-focus wedge between the two regions
            ff = all(Delta(ms_ + d, 1.0, lam*(ms_ + d)) < 0 for d in (-1e-4, 1e-4))
            out.append(dict(lam=lam, m=ms_, between=[ka, kb], kind="switch" if ff else "wedge edge"))
    return out


def switch():
    lams = np.r_[np.linspace(0.02, 0.1, 9), np.linspace(0.105, 0.115, 6), np.linspace(0.12, 0.6, 17)]
    with ProcessPoolExecutor(12) as ex:
        res = list(ex.map(switch_at, lams))
    flat = [s for r in res for s in r]
    json.dump(flat, open(os.path.join(DATA, "leaves_switch.json"), "w"), indent=1)
    for s in flat:
        print("lambda %.4f  m* = %.6f   %s -> %s  (%s)" % (s["lam"], s["m"], *s["between"], s["kind"]))
    S = np.array([(s["lam"], s["m"]) for s in flat if s["kind"] == "switch"])
    S = S[np.argsort(S[:, 0])][:4]
    c = np.polyfit(S[:, 0], S[:, 1], 2)
    print("switching curve extrapolated to lambda = 1/9: m = %.5f  (sqrt 3 = %.5f)" % (np.polyval(c, 1/9), np.sqrt(3)))


def ff_boundary():
    """Boundary Delta = 0 of the focus-focus region in (lambda, m): n3 = 1, B3 = lambda m."""
    out = []
    for lam in np.linspace(0.0, 0.6, 400):
        f = lambda m: Delta(m, 1.0, lam*m)
        ms = np.linspace(0.01, 4, 2000)
        v = np.array([f(m) for m in ms])
        for i in np.where(np.diff(np.sign(v)) != 0)[0]:
            out.append((lam, ms[i]))
    return np.array(out)


def plot():
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    G = json.load(open(os.path.join(DATA, "leaves_grid.json")))
    fig, ax = plt.subplots(figsize=(6.4, 4.6))
    col = {"HH": "#257de0", "anti": "#f47230", "open": "0.5", "rod": "k"}
    for kind, c in col.items():
        P = np.array([(g["lam"], g["m"]) for g in G if g["end"] == kind])
        if len(P):
            ax.scatter(P[:, 0], P[:, 1], s=9, color=c, label={"HH": "arc ends at an HH helix",
                       "anti": "arc ends at the anti-aligned rod", "open": "unresolved", "rod": "back to the rod"}[kind])
    B = ff_boundary()
    ax.plot(B[:, 0], B[:, 1], ".", ms=1.2, color="0.3", label=r"$\Delta = 0$ (edge of focus-focus rods)")
    sw = os.path.join(DATA, "leaves_switch.json")
    if os.path.exists(sw):
        S = np.array([(s["lam"], s["m"]) for s in json.load(open(sw)) if s.get("kind") == "switch"])
        if len(S):
            ax.plot(S[:, 0], S[:, 1], "k-", lw=1.4, label="switching curve")
    ax.plot(*CUSP, "k*", ms=10, label=r"cusp $(1/9, \sqrt{3})$")
    ax.set(xlabel=r"$\lambda$", ylabel=r"$m$")
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    for s in ("top", "right"):
        ax.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(IMG, "leaves_switching.png"), dpi=170)
    fig.savefig(os.path.join(IMG, "leaves_switching.pdf"))


if __name__ == "__main__":
    cmd = sys.argv[1] if len(sys.argv) > 1 else "grid"
    if cmd == "one":
        r = Leaf(float(sys.argv[2]), float(sys.argv[3])).arc()
        print({k: v for k, v in r.items() if k != "path"})
    else:
        {"grid": grid, "switch": switch, "plot": plot}[cmd]()
