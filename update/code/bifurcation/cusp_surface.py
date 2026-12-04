#!/usr/bin/env python3
"""The cusp of the bifurcation set in the thesis variables (m, lambda), nu = 1/3, eps = 0.

The straight rod's spectrum is fixed by the scaled cubic (thesis variables, x = K mu / M)

    cbar(x) = x^3 + x^2 + x/m^2 + lambda/m^2 ,

whose discriminant is D(m, lambda)/m^6,  D = m^2 - 4 + 18 m^2 lambda - 4 m^4 lambda - 27 m^2 lambda^2.
Every real root x gives a pair of eigenvalues +-i(x + 1 + nu) in t; a complex pair sigma +- i kappa gives the
focus-focus quartet +-kappa +- i(sigma + 1 + nu).  The thesis's Floquet multipliers (Euler parameters, period
L = 4 pi/(1 + nu)) are exp(L * eigenvalue); this was checked against the monodromy matrix of
continuation/parameter-plane/spectrum.f90.

Solving cbar(x) = 0 for lambda gives the real-root surface as a graph over (x, m):

    lambda = -m^2 x^3 - m^2 x^2 - x .

Over (lambda, m) it is the classical cusp-catastrophe surface: one sheet where D < 0 (the real root is the
spectator; the rod is focus-focus x centre and carries the homoclinic orbit), three sheets where D > 0 (all
roots real: elliptic^3).  Its fold projects to D = 0, the Hamiltonian-Hopf thresholds lambda_+-(m), and the
two fold lines meet at the cusp (m, lambda, x) = (sqrt 3, 1/9, -1/3), a triple root.

Markings:
  - fold (Hamiltonian-Hopf) curve and its shadow D = 0 on the floor;
  - bifurcation diagrams: slices m = const (x against lambda) at m = 1.5 (no fold), sqrt 3 (cusp), 2.2 (two folds);
  - lines of constant x where a multiplier from a real root sits at -1 or +1 (resonances, not changes of type):
      exp(L i (x + 1 + nu)) = -1  at x = -1/3 (and -1),  = +1 at x = -2/3 and x = 0.
    On D < 0 the line x = -1/3 is the resonance eta = 0, lambda = (9 - 2 m^2)/27; it runs into the cusp.

Outputs: ../img/cusp-3d.{png,pdf}            the surface
         ../img/cusp-3d-rot.{png,pdf}        the same, rotated by 90 degrees about the vertical axis
         ../img/parameter-plane-spectrum.{png,pdf}  the (lambda, m) plane coloured by spectral type, with
                                             the same curves and unit-circle insets of the Floquet multipliers;
                                             the AUTO collision curves (spectrum_curves.dat) are overlaid if present.
Usage: python3 cusp_surface.py
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.patches import Patch
from matplotlib.lines import Line2D
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

HERE = os.path.dirname(os.path.abspath(__file__))
IMG = os.path.join(HERE, "..", "img")
SPEC = os.path.join(HERE, "..", "continuation", "parameter-plane", "spectrum_curves.dat")
NU = 1/3
L = 4*np.pi/(1 + NU)
SQ3 = np.sqrt(3.0)

C_FF = "#4a7fb5"      # focus-focus x centre (D < 0): homoclinic orbit exists
C_E3 = "#e8a33d"      # elliptic^3 (D > 0)
C_FOLD = "#8b4513"     # fold / Hamiltonian-Hopf thresholds (a colour used for nothing else)
C_CUSP = "#c0392b"
C_MINUS = "#7b3fa0"   # multiplier -1
C_PLUS = "#2e8b57"    # multiplier +1
C_ZERO = "0.45"       # zero field x = 0: the trivial pair at +1


def D(m, lam, e=0.0):
    """Discriminant sign function. For e = 0 this is D(m, lambda) of the paper; for e > 0 it is the
    discriminant of the extensible cubic (same sign convention: D < 0 <=> a complex pair)."""
    if e == 0.0:
        return m**2 - 4 + 18*m**2*lam - 4*m**4*lam - 27*m**2*lam**2
    a, b, c, d = coeffs(m, lam, e)
    return b**2*c**2 - 4*a*c**3 - 4*b**3*d - 27*a**2*d**2 + 18*a*b*c*d


def coeffs(m, lam, e=0.0):
    """Extensible spectral cubic (thesis perturbation 1/J = 1/K_a = eps, T = 1), Lambda = i(x + 1 + nu):
    m^2 x^3 + m^2 (1 + eps lam) x^2 + (1 + eps lam m^2) x + lam (1 + eps) = 0.
    Derived symbolically from the linearisation at the straight rod; checked against the 9D Jacobian."""
    return (m**2, m**2*(1 + e*lam), 1 + e*lam*m**2, lam*(1 + e))


def lam_of(x, m, e=0.0):
    """lambda on the real-root surface (lambda enters the cubic linearly)."""
    return -(m**2*x**3 + m**2*x**2 + x)/(1 + e*(1 + m**2*x**2 + m**2*x))


def cusp(e=0.0):
    """Triple root (x, m, lambda)."""
    if e == 0.0:
        return -1/3, SQ3, 1/9
    from scipy.optimize import fsolve
    def F(z):
        x, m, l = z
        c = coeffs(m, l, e)
        return [np.polyval(c, x), np.polyval(np.polyder(c), x), np.polyval(np.polyder(c, 2), x)]
    return tuple(fsolve(F, [-1/3, SQ3, 1/9], xtol=1e-14))


def fold_x(m, e=0.0):
    """x of the two folds at fixed m (zeros of d lambda/dx), or None below the cusp."""
    P = np.array([m**2, m**2, 1.0, 0.0])
    Q = np.array([e*m**2, e*m**2, 1 + e])
    num = np.polysub(np.polymul(np.polyder(P), Q), np.polymul(P, np.polyder(Q)))
    r = np.roots(num)
    r = np.sort(r[(abs(r.imag) < 1e-10) & (r.real > -1.0) & (r.real < 0.0)].real)
    return r if len(r) == 2 else None


def fold(ys):
    """Double root y of cbar: 1/m^2 = -3y^2 - 2y, lambda = m^2 y^2 (1 + 2y), -2/3 < y < 0."""
    m = 1/np.sqrt(-3*ys**2 - 2*ys)
    return m, m**2*ys**2*(1 + 2*ys)


def lam_pm(m):
    r = 2*(m**2 - 3)**1.5/m
    return (9 - 2*m**2 - r)/27, (9 - 2*m**2 + r)/27


def multipliers(m, lam, e=0.0):
    """The six Floquet multipliers exp(L * eigenvalue) of the straight rod."""
    out = []
    for x in np.roots(coeffs(m, lam, e)):
        if abs(x.imag) < 1e-12:
            w = x.real + 1 + NU
            out += [np.exp(1j*L*w), np.exp(-1j*L*w)]
        elif x.imag > 0:
            k, w = x.imag, x.real + 1 + NU
            out += [np.exp(L*(s*k + 1j*t*w)) for s in (1, -1) for t in (1, -1)]
    return np.array(out)


# ------------------------------------------------------------------ 3D surface
def surface(azim=-58, name="cusp-3d", legend=True, wall=None, ax=None, title=None, eps=0.0):
    LAM = (-0.35, 0.45)
    MR = (1.0, 3.0)
    XR = (-1.25, 0.3)
    ms = np.linspace(*MR, 161)
    # x-grid of each row with the D = 0 points as exact grid lines, so the blue/orange boundary is smooth:
    # the folds x_d = (-1 +- sqrt(1 - 3/m^2))/3 and the other root at the same lambda, x_o = -1 - 2 x_d
    # (all equal to -1/3 for m <= sqrt 3).
    nseg = 62
    rows = []
    xc, mc, lc = cusp(eps)
    for mm in ms:
        xd = fold_x(mm, eps) if mm > mc else None
        if xd is None:
            br = np.full(4, xc)
        else:
            ld = lam_of(xd, mm, eps)
            br = np.sort(np.r_[xd, -(1 + eps*ld) - 2*xd])     # other root: the three roots sum to -(1+eps lam)
        br = np.clip(br, *XR)
        knots = np.r_[XR[0], br, XR[1]]
        rows.append(np.concatenate([np.linspace(knots[q], knots[q + 1], nseg, endpoint=(q == 4))
                                    for q in range(5)]))
    X = np.array(rows)
    xs = X[0]
    Mg = np.repeat(ms[:, None], X.shape[1], axis=1)
    Lg = lam_of(X, Mg, eps)
    inside = (Lg >= LAM[0]) & (Lg <= LAM[1])
    # Smooth edges: along each row (fixed m), move an outside vertex next to an inside one onto the exact
    # boundary lambda(x, m) = bound (bisection in x), instead of dropping the whole cell (staircase edges).
    X = X.copy()
    snapped = inside.copy()
    for i, mm in enumerate(ms):
        for j in range(X.shape[1]):
            if inside[i, j]:
                continue
            for jn in (j - 1, j + 1):
                if 0 <= jn < X.shape[1] and inside[i, jn]:
                    b = LAM[1] if Lg[i, j] > LAM[1] else LAM[0]
                    lo, hi = X[i, jn], X[i, j]
                    for _ in range(50):
                        mid = 0.5*(lo + hi)
                        if (lam_of(mid, mm, eps) - b)*(lam_of(lo, mm, eps) - b) <= 0:
                            hi = mid
                        else:
                            lo = mid
                    X[i, j] = 0.5*(lo + hi)
                    snapped[i, j] = True
                    break
    inside = snapped
    Lg = lam_of(X, Mg, eps)
    Lp = np.where(inside, Lg, np.nan)
    # colour each cell by D at its centre (plot_surface takes the colour of a cell from its first corner)
    Xc, Mc = 0.5*(X[:-1, :-1] + X[1:, 1:]), 0.5*(Mg[:-1, :-1] + Mg[1:, 1:])
    col = np.zeros(X.shape, int)
    col[:-1, :-1] = np.where(D(Mc, lam_of(Xc, Mc, eps), eps) < 0, 0, 1)
    rgba = np.zeros(X.shape + (4,))
    for k, c in enumerate((C_FF, C_E3)):
        rgba[col == k] = matplotlib.colors.to_rgba(c, 0.78)
    rgba[~inside] = (0, 0, 0, 0)

    standalone = ax is None
    if standalone:
        fig = plt.figure(figsize=(10, 9.5 if legend else 8.0))
        ax = fig.add_subplot(111, projection="3d", computed_zorder=False)
    ax.plot_surface(Lp, Mg, X, facecolors=rgba, rstride=1, cstride=1, linewidth=0, antialiased=True,
                    shade=False, zorder=1)
    zfloor = XR[0]

    # fold curve on the surface, and its shadow D = 0 on the floor
    mfs = np.linspace(mc + 1e-6, MR[1], 1500)
    br0, br1 = [], []
    for mm in mfs:
        xd = fold_x(mm, eps)
        if xd is not None:
            br0.append((lam_of(xd[0], mm, eps), mm, xd[0])); br1.append((lam_of(xd[1], mm, eps), mm, xd[1]))
    fcurve = np.array(br0[::-1] + [(lc, mc, xc)] + br1)            # one curve through the cusp
    lf, mf, ys = fcurve.T
    ok = (mf >= MR[0]) & (mf <= MR[1]) & (lf >= LAM[0]) & (lf <= LAM[1])
    ax.plot(lf[ok], mf[ok], ys[ok], color=C_FOLD, lw=2.2, zorder=5)
    ax.plot(lf[ok], mf[ok], np.full(ok.sum(), zfloor), color=C_FOLD, lw=1.2, ls="--", zorder=2)
    if eps != 0.0:                                                 # the eps = 0 fold on the floor, for reference
        ys0 = np.linspace(-2/3 + 1e-4, -1e-4, 1500)
        m0, l0 = fold(ys0)
        k0 = (m0 >= MR[0]) & (m0 <= MR[1]) & (l0 >= LAM[0]) & (l0 <= LAM[1])
        ax.plot(l0[k0], m0[k0], np.full(k0.sum(), zfloor), color="k", lw=0.9, ls=":", zorder=2)
        ax.plot([1/9], [SQ3], [zfloor], marker="*", ms=8, mfc="none", mec="k", zorder=3)
    ax.plot([lc], [mc], [xc], marker="*", ms=16, color=C_CUSP, zorder=6)
    ax.plot([lc], [mc], [zfloor], marker="*", ms=10, color=C_CUSP, zorder=3)
    ax.plot([lc, lc], [mc, mc], [zfloor, xc], color=C_CUSP, lw=0.8, ls=":", zorder=3)

    # bifurcation diagrams: slices m = const
    slices = ((1.5, "m = 1.5"), (SQ3, r"m = $\sqrt{3}$"), (2.2, "m = 2.2")) if eps == 0.0 else \
        ((1.5, "m = 1.5"), (mc, r"m = $m_c$"), (2.2, "m = 2.2"))
    for mm, lab in slices:
        xl = np.linspace(*XR, 500)
        lam = lam_of(xl, mm, eps)
        ok = (lam >= LAM[0]) & (lam <= LAM[1])
        ax.plot(lam[ok], np.full(ok.sum(), mm), xl[ok], color="0.15", lw=1.6, zorder=4)
        j = np.where(ok)[0][-1]
        ax.text(lam[j], mm, xl[j] + 0.06, lab, fontsize=9, zorder=7)

    # lines of constant x: multipliers at -1 / +1
    for x0, c, ls in ((-1/3, C_MINUS, "-"), (-1.0, C_MINUS, "-"), (-2/3, C_PLUS, "-"), (0.0, C_ZERO, "-")):
        lam = lam_of(x0, ms, eps)
        ok = (lam >= LAM[0]) & (lam <= LAM[1])
        ax.plot(lam[ok], ms[ok], np.full(ok.sum(), x0), color=c, lw=1.8, ls=ls, zorder=4)
        # projection onto the floor (with the shadow D = 0)
        ax.plot(lam[ok], ms[ok], np.full(ok.sum(), zfloor), color=c, lw=1.1, ls="--", zorder=2)
    # translucent horizontal planes at the resonance levels x = -1/3 (multiplier -1) and x = -2/3 (+1)
    for x0, c in ((-1/3, C_MINUS), (-2/3, C_PLUS), (0.0, C_ZERO)):
        ax.add_collection3d(Poly3DCollection(
            [[(LAM[0], MR[0], x0), (LAM[1], MR[0], x0), (LAM[1], MR[1], x0), (LAM[0], MR[1], x0)]],
            facecolor=c, alpha=0.22, edgecolor=c, lw=0.8, zorder=3))

    ax.set_xlim(*LAM); ax.set_ylim(*MR); ax.set_zlim(*XR)
    ax.set_xlabel(r"$\bar\lambda$", fontsize=13); ax.set_ylabel(r"$m$", fontsize=13); ax.set_zlabel(r"real root $x$")
    ax.view_init(elev=24, azim=azim)
    handles = [Patch(color=C_FF, label=r"$D<0$: focus–focus $\times$ centre (one sheet; homoclinic orbit)"),
               Patch(color=C_E3, label=r"$D>0$: elliptic$^3$ (three sheets)"),
               Line2D([], [], color=C_FOLD, lw=2.2, label="fold = Hamiltonian–Hopf thresholds"),
               Line2D([], [], color=C_FOLD, lw=1.2, ls="--", label=r"projections onto the floor (fold: $D=0$)"),
               Patch(facecolor=C_MINUS, alpha=0.35, label=r"plane $x=-\frac{1}{3}$ (multiplier $-1$)"),
               Patch(facecolor=C_PLUS, alpha=0.35, label=r"plane $x=-\frac{2}{3}$ (multiplier $+1$)"),
               Line2D([], [], color="0.15", lw=1.6, label="bifurcation diagrams, $m$ fixed"),
               Line2D([], [], color=C_MINUS, lw=1.8,
                      label=(r"multiplier $-1$ ($x=-\frac{1}{3}$: resonance $\eta=0$; $x=-1$)" if eps == 0.0
                             else r"multiplier $-1$ ($x=-\frac{1}{3}$, $x=-1$)")),
               Line2D([], [], color=C_PLUS, lw=1.8, label=r"multiplier $+1$ ($x=-\frac{2}{3}$)"),
               Line2D([], [], color=C_ZERO, lw=1.8, label=r"zero field $x=0$: trivial pair, a multiplier at $+1$"),
               Patch(facecolor=C_ZERO, alpha=0.35, label=r"plane $x=0$ (zero field)"),
               Line2D([], [], color=C_CUSP, marker="*", ls="", ms=12,
                      label=(r"cusp $(\sqrt{3},\frac{1}{9})$: triple root, all multipliers $-1$" if eps == 0.0 else
                             r"cusp $(m,\bar\lambda)=(%.4f, %.4f)$: triple root $x=%.4f$" % (mc, lc, xc)))]
    if eps != 0.0:
        handles.append(Line2D([], [], color="k", lw=0.9, ls=":", marker="*", mfc="none", mec="k",
                              label=r"fold and cusp at $\epsilon=0$ (floor), for comparison"))
    if not standalone:
        ax.set_title(title, fontsize=13)
        return handles
    if legend:
        fig.legend(handles=handles, loc="lower center", ncol=2, fontsize=8.5, framealpha=0.95)
    ax.set_title(r"Real roots of $\bar c(x)=x^3+x^2+x/m^2+\bar\lambda/m^2$ ($\nu=1/3$, $\epsilon=0$)", fontsize=11)
    fig.subplots_adjust(left=0.0, right=1.0, top=0.95, bottom=0.17 if legend else 0.02)
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(IMG, name + "." + ext), dpi=200)
    plt.close(fig)


def surface_pair(eps=0.0, name="cusp-3d-pair"):
    """(a) and (b) side by side with one shared legend: ../img/<name>.{png,pdf}"""
    fig = plt.figure(figsize=(16, 8.6 if eps == 0.0 else 9.0))
    a1 = fig.add_subplot(1, 2, 1, projection="3d", computed_zorder=False)
    a2 = fig.add_subplot(1, 2, 2, projection="3d", computed_zorder=False)
    h = surface(ax=a1, title="(a)", eps=eps)
    surface(azim=-58 + 90, wall="low", ax=a2, title="(b) rotated by 90°", eps=eps)
    if eps != 0.0:
        fig.suptitle(r"extensible rod, $\epsilon=%g$ (perturbation $1/J=1/K_a=\epsilon$), $\nu=1/3$" % eps,
                     fontsize=14, y=0.995)
        fig.subplots_adjust(left=0.0, right=1.0, top=0.92, bottom=0.17, wspace=0.0)
    else:
        fig.subplots_adjust(left=0.0, right=1.0, top=0.97, bottom=0.15, wspace=0.0)
    fig.legend(handles=h, loc="lower center", ncol=3, fontsize=11.5, framealpha=0.95)
    for ext in ("png", "pdf"):                       # cropped, so the pair spans the text width
        fig.savefig(os.path.join(IMG, name + "." + ext), dpi=200, bbox_inches="tight", pad_inches=0.03)
    plt.close(fig)


# ------------------------------------------------------------------ parameter plane
def plane():
    LAM = (-0.35, 0.6)
    MR = (0.5, 3.2)
    lg = np.linspace(*LAM, 800)
    mg = np.linspace(*MR, 700)
    Lg, Mg = np.meshgrid(lg, mg)
    cls = np.where(D(Mg, Lg) < 0, 0, 1)

    fig, ax = plt.subplots(figsize=(9, 9.2))
    # vector fill (a rasterised mesh is embedded as a 1-bit indexed image that some PDF viewers misplace)
    ax.contourf(lg, mg, D(Mg, Lg), levels=[-1e9, 0, 1e9], colors=[C_FF, C_E3], antialiased=False)

    # Hamiltonian-Hopf thresholds and cusp
    m = np.linspace(SQ3, MR[1], 600)
    lm, lp = lam_pm(m)
    ax.plot(lm, m, color=C_FOLD, lw=2); ax.plot(lp, m, color=C_FOLD, lw=2)
    # lines where a real root gives multiplier -1 / +1
    for x0, c, ls in ((-1/3, C_MINUS, "-"), (-1.0, C_MINUS, "-"), (-2/3, C_PLUS, "-"), (0.0, C_ZERO, "-")):
        lam = lam_of(x0, mg)
        ax.plot(lam, mg, color=c, lw=1.6, ls=ls)
    ax.axvline(0, color=C_ZERO, lw=1.6)
    ax.axhline(SQ3, color="0.3", lw=0.8, ls=":")
    ax.axhline(2.0, color="0.3", lw=0.8, ls=":")
    ax.plot(1/9, SQ3, "*", ms=16, color=C_CUSP, zorder=6)

    # AUTO collision curves, if computed
    if os.path.exists(SPEC):
        d = np.loadtxt(SPEC)
        ax.plot(d[::6, 1], d[::6, 2], "o", ms=2.5, mfc="white", mec="k", mew=0.6, zorder=5)

    # point A below is the reference rod (1, 0.3) of the paper's computations (named in the legend)
    # the two sides of the resonance eta = 0 (the purple curve through the cusp) in the focus-focus region
    for (l, mm), lab in (((0.10, 1.45), r"$\eta>0$"), ((0.50, 0.80), r"$\eta<0$")):
        ax.text(l, mm, lab, fontsize=14, color="white", fontweight="bold", ha="center", va="center")

    # unit-circle insets of the Floquet multipliers, keyed by letter to points in the plane
    insets = [("A", (0.30, 1.0), (0.42, 0.03)), ("B", (0.05, 2.0), (0.03, 0.36)),
              ("C", (-0.15, 3.0), (0.03, 0.62)), ("D", (0.45, 2.6), (0.82, 0.80)),
              ("E", (1/3 - 2*1.2**2/27, 1.2), (0.20, 0.03)),
              ("F", (2/3 - 4*1.2**2/27, 1.2), (0.64, 0.03)),          # F on the green line x = -2/3
              ("G", (0.10, 1.2), (0.03, 0.08))]                       # G: same type as A, opposite detuning
    th = np.linspace(0, 2*np.pi, 200)
    for key, (l, mm), (fx, fy) in insets:
        mu = multipliers(mm, l)
        ia = ax.inset_axes([fx, fy, 0.15, 0.15])
        ia.plot(np.cos(th), np.sin(th), color="0.4", lw=0.8)
        ia.axhline(0, color="0.8", lw=0.5); ia.axvline(0, color="0.8", lw=0.5)
        r = np.abs(mu)
        # radii off the circle are compressed for display: |mu| > 1 drawn outside, < 1 inside
        z = mu/r*(1 + 0.3*np.tanh(np.log(r)/3))
        on = np.isclose(r, 1, atol=1e-9)
        ia.plot(z[on].real, z[on].imag, "o", ms=4, color=C_E3, mec="k", mew=0.5)
        ia.plot(z[~on].real, z[~on].imag, "o", ms=4, color=C_FF, mec="k", mew=0.5)
        ia.set_xlim(-1.45, 1.45); ia.set_ylim(-1.45, 1.45); ia.set_aspect("equal")
        ia.set_xticks([]); ia.set_yticks([])
        ia.text(-1.35, 1.1, key, fontsize=9, fontweight="bold")
        ax.plot(l, mm, "o", ms=11, color="white", mec="k", zorder=6)
        ax.text(l, mm, key, ha="center", va="center", fontsize=7, fontweight="bold", zorder=7)

    ax.set_xlim(*LAM); ax.set_ylim(*MR)
    ax.set_xlabel(r"$\bar\lambda$", fontsize=13); ax.set_ylabel(r"$m$", fontsize=13)
    ax.set_title(r"Spectrum of the straight rod ($\nu=1/3$, $\epsilon=0$): Floquet multipliers "
                 r"$e^{4\pi\Lambda/(1+\nu)}$", fontsize=10)
    handles = [Patch(color=C_FF, label=r"$D<0$: quartet off $|\mu|=1$ + one pair on it (FF$\times$E)"),
               Patch(color=C_E3, label=r"$D>0$: all six on $|\mu|=1$ (elliptic$^3$)"),
               Line2D([], [], color=C_FOLD, lw=2, label=r"Hamiltonian–Hopf $\bar\lambda_\pm(m)$ (collision)"),
               Line2D([], [], color=C_MINUS, lw=1.6, label=r"a multiplier at $-1$ (incl. resonance $\eta=0$)"),
               Line2D([], [], color=C_PLUS, lw=1.6, label=r"a multiplier at $+1$"),
               Line2D([], [], color=C_ZERO, lw=1.6, label=r"zero field $\bar\lambda=0$: trivial pair, a multiplier at $+1$"),
               Line2D([], [], marker="o", ls="", mfc="white", mec="k", label="AUTO collision curves"),
               Line2D([], [], marker="*", ls="", color=C_CUSP, ms=12, label=r"cusp $(\frac{1}{9},\sqrt{3})$")]
    handles.append(Line2D([], [], marker="o", ls="", ms=6, color=C_E3, mec="k",
                          label=r"inset: multiplier on $|\mu|=1$"))
    handles.append(Line2D([], [], marker="o", ls="", ms=6, color=C_FF, mec="k",
                          label=r"inset: off $|\mu|=1$ (radius compressed)"))
    handles.append(Line2D([], [], color="0.3", lw=0.8, ls=":",
                          label=r"$m=\sqrt{3}$ (cusp level) and $m=2$ (zero-field threshold)"))
    handles.append(Line2D([], [], marker="o", ls="", ms=9, mfc="white", mec="k",
                          label="A–G: points of the insets (A: the reference rod (1, 0.3))"))
    handles.append(Line2D([], [], ls="", label=r"$\eta\gtrless0$: detuning $\eta=\bar\Omega-\bar\omega$, sign changes on the resonance"))
    ax.legend(handles=handles, loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=2, fontsize=8,
              framealpha=0.95)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(os.path.join(IMG, "parameter-plane-spectrum." + ext), dpi=200)
    plt.close(fig)


if __name__ == "__main__":
    surface()
    surface(azim=-58 + 90, name="cusp-3d-rot", legend=False, wall="low")
    surface_pair()
    surface_pair(eps=0.05, name="cusp-3d-pair-eps0.05")
    surface_pair(eps=0.3, name="cusp-3d-pair-eps0.3")
    plane()
