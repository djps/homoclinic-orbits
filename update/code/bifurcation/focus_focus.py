#!/usr/bin/env python3
"""What a focus-focus x centre equilibrium looks like: the straight rod (m, lambda) = (1, 0.3), nu = 1/3, eps = 0.

(a) Eigenvalues of the linearisation (9D, numerical Jacobian): the focus-focus quartet +-kappa +- i omega, the
    centre (spectator) pair +-i Omega, and three zeros (the Casimir directions, normal to the leaf).
(b) Schematic of the linear flow on the leaf, R^6 = R^4 (focus-focus block) x R^2 (centre):
    in the unstable 2-plane W^u orbits spiral out (e^{kappa s} e^{i omega s}), in the stable 2-plane W^s they
    spiral in, and the centre plane carries closed oscillations at frequency Omega. R^4 is drawn projected to
    R^3, so the two planes appear to meet in a line; in R^4 they meet only at the rod.
(c) The actual homoclinic orbit (Theorem hom), integrated in 9D from d0 = 1e-8 along the unstable eigenvector,
    in the complex coordinates z_u, z_s, z_c of the unstable, stable and centre eigenvectors (left eigenvectors),
    drawn log-polar: radius log10(|z|/1e-9), angle arg z. It leaves along a spiral in the unstable plane, returns
    along a spiral in the stable plane, and never excites the centre (|z_c| stays at round-off): the
    homoclinic orbit lives in W^u = W^s, which is tangent to the focus-focus block.

Output: ../img/focus-focus.{png,pdf}
"""
import os, sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "reversible_shooting"))
import reversible_shooting as R

IMG = os.path.join(HERE, "..", "img")
C_FF, C_S, C_C = "#4a7fb5", "#e8a33d", "#2e8b57"

rod = R.Rod(0.0)
y0 = np.array([0, 0, 1.0, 0, 0, 1.0, 0, 0, 0.3])
J = R.jac(lambda y: rod.rhs(0, y), y0)
w, V = np.linalg.eig(J)
wl, VL = np.linalg.eig(J.T)


def pick(cond):
    return max(range(9), key=lambda i: cond(w[i]))


iu = pick(lambda z: z.real + 1e-3*z.imag)          # kappa + i omega
is_ = pick(lambda z: -z.real + 1e-3*z.imag)        # -kappa + i omega
ic = pick(lambda z: (abs(z.real) < 1e-8)*z.imag)   # i Omega
kap, om, Om = w[iu].real, w[iu].imag, w[ic].imag


def left(i):
    j = np.argmin(abs(wl - w[i]))
    l = VL[:, j]
    return l/(l @ V[:, i])


Lu, Ls, Lc = left(iu), left(is_), left(ic)

fig = plt.figure(figsize=(14, 5.4))

# (a) eigenvalues
ax = fig.add_subplot(1, 3, 1)
for s1 in (1, -1):
    for s2 in (1, -1):
        ax.plot(s1*kap, s2*om, "o", ms=9, color=C_FF, mec="k")
for s2 in (1, -1):
    ax.plot(0, s2*Om, "o", ms=9, color=C_C, mec="k")
ax.plot(0, 0, "x", ms=9, color="0.3", mew=2)
ax.axhline(0, color="0.6", lw=0.8); ax.axvline(0, color="0.6", lw=0.8)
ax.annotate(r"$\pm\bar\kappa\pm\mathrm{i}\bar\omega$" + "\nfocus–focus quartet", (kap, om), xytext=(0.25, 1.45),
            fontsize=9, arrowprops=dict(arrowstyle="->", lw=0.7))
ax.annotate(r"$\pm\mathrm{i}\bar\Omega$" + "\ncentre (spectator)", (0, Om), xytext=(-1.35, 1.35), fontsize=9,
            arrowprops=dict(arrowstyle="->", lw=0.7))
ax.annotate("3 zeros: Casimirs\n(normal to the leaf)", (0, 0), xytext=(-1.35, -0.55), fontsize=8,
            arrowprops=dict(arrowstyle="->", lw=0.7))
ax.text(-1.4, -1.65, r"$\bar\kappa=%.4f$, $\bar\omega=%.4f$, $\bar\Omega=%.4f$" % (kap, om, Om), fontsize=8)
ax.set_xlim(-1.5, 1.5); ax.set_ylim(-1.8, 1.8); ax.set_aspect("equal")
ax.set_xlabel(r"Re $\Lambda$"); ax.set_ylabel(r"Im $\Lambda$")
ax.set_title("(a) eigenvalues of the straight rod", fontsize=10)

# (b) schematic of the linear flow: three invariant 2-planes of the leaf R^6 = W^u x W^s x E^c
ax = fig.add_subplot(1, 3, 2)
ax.set_axis_off()
ax.set_title("(b) linear flow on the leaf: $\\mathbb{R}^6=W^u\\oplus W^s\\oplus E^c$", fontsize=10)
th = np.linspace(0, 2*np.pi, 200)
tt = np.linspace(-5, 0.35, 500)
k, o = 0.5, 2.4
specs = [("$W^u$: spirals out\n$\\propto e^{(\\bar\\kappa+\\mathrm{i}\\bar\\omega)t}$", C_FF, +1),
         ("$W^s$: spirals in\n$\\propto e^{(-\\bar\\kappa+\\mathrm{i}\\bar\\omega)t}$", C_S, -1),
         ("$E^c$ (spectator):\nclosed orbits at $\\bar\\Omega$", C_C, 0)]
for j, (lab, c, sgn) in enumerate(specs):
    ia = ax.inset_axes([0.0 + j*0.34, 0.22, 0.31, 0.62])
    if sgn:
        for ph in (0, 2*np.pi/3, 4*np.pi/3):
            r = np.exp(k*tt)
            x, y = r*np.cos(o*tt + ph), r*np.sin(o*tt + ph)
            ia.plot(x, y, color=c, lw=1.3)
            i0, i1 = (len(tt) - 40, len(tt) - 30) if sgn > 0 else (len(tt) - 30, len(tt) - 40)
            ia.annotate("", xy=(x[i1], y[i1]), xytext=(x[i0], y[i0]),
                        arrowprops=dict(arrowstyle="-|>", color=c, lw=1.2))
    else:
        for a_ in (0.4, 0.75, 1.1):
            ia.plot(a_*np.cos(th), a_*np.sin(th), color=c, lw=1.3)
            ia.annotate("", xy=(a_*np.cos(0.3), a_*np.sin(0.3)), xytext=(a_, 0),
                        arrowprops=dict(arrowstyle="-|>", color=c, lw=1.2))
    ia.plot(0, 0, "o", color="k", ms=4)
    ia.set_xlim(-1.35, 1.35); ia.set_ylim(-1.35, 1.35); ia.set_aspect("equal")
    ia.set_xticks([]); ia.set_yticks([])
    ia.set_xlabel(lab, fontsize=8.5, color=c)
ax.text(0.5, 0.06, "the rod is the origin of each plane; on the leaf the flow is the product of the three\n"
        "(the focus–focus block $W^u\\oplus W^s$ rotates as one, at $\\bar\\omega$)", ha="center", fontsize=8,
        transform=ax.transAxes)

# (c) the homoclinic orbit in eigen-coordinates, log-polar
d0 = 1e-8
v = V[:, iu]
ystart = y0 + d0*(v/np.linalg.norm(v)).real
S = 2*np.log(1/d0)/kap + 4
sol = rod.flow(ystart, S, dense_output=True)
ss = np.linspace(0, S, 6000)
Y = sol.sol(ss).T - y0
zu, zs, zc = Y @ Lu, Y @ Ls, Y @ Lc
rho0 = 1e-9


def lp(z):
    r = np.log10(np.maximum(abs(z), rho0)/rho0)
    return r*np.cos(np.angle(z)), r*np.sin(np.angle(z))


ax = fig.add_subplot(1, 3, 3)
apex = np.argmax(np.linalg.norm(Y, axis=1))
x, y = lp(zu[:apex]); ax.plot(x, y, color=C_FF, lw=1.2, label=r"$z_u$ (unstable plane), leaving")
x, y = lp(zs[apex:]); ax.plot(x, y, color=C_S, lw=1.2, label=r"$z_s$ (stable plane), returning")
x, y = lp(zc); ax.plot(x, y, ".", ms=2, color=C_C, label=r"$z_c$ (centre): $|z_c|\leq10^{%d}$" % int(np.ceil(np.log10(abs(zc).max()))))
for rr in (2, 4, 6, 8):
    ax.plot(rr*np.cos(th), rr*np.sin(th), color="0.85", lw=0.6)
    ax.text(rr*0.71, rr*0.71, r"$10^{%d}$" % (rr - 9), fontsize=7, color="0.5")
ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
ax.legend(fontsize=8, loc="lower left")
ax.set_title("(c) the homoclinic orbit in eigen-coordinates\n(log-polar: radius $\\log_{10}|z|$, angle arg $z$)",
             fontsize=10)

fig.tight_layout()
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(IMG, "focus-focus." + ext), dpi=200)
print("kappa %.4f omega %.4f Omega %.4f; max |z_c| %.1e; apex at s = %.2f of %.2f" % (kap, om, Om, abs(zc).max(),
                                                                                     ss[apex], S))
