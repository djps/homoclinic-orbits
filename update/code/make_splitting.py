#!/usr/bin/env python3
"""
Cusp geometry and breakup of the homoclinic orbit under isotropic extensibility.

Produces splitting.pdf (and .png) for the notes on the last two open problems.

(a) Depressed-cubic plane. With c(mu)/K = x^3 + a x + b, x = mu + m3/(3K),
        a = (K n3 - m3^2/3)/K^2,   b = (K^2 B3 - K m3 n3/3 + 2 m3^3/27)/K^3,
    Delta = -K^4 (4 a^3 + 27 b^2). Shaded: Delta < 0 (homoclinic orbit exists).
    Colour: detuning ratio |delta|/kappa = 3|x0| / sqrt(3 x0^2 + 4a), with x0 the
    real root, delta = nu0 - sigma the gap between the spectator (centre)
    frequency and the focus-focus frequency. The ratio is 0 on the exact
    resonance b = 0, sqrt(3) on a = 0, and infinite on the fold edges.
    Lines: the two parameter paths used in (b) (n3 = 1, B3 = -0.3 and +0.3).
(b) Centre-mode amplitude A acquired by the perturbed unstable orbit on its
    return to the straight rod, divided by the perturbation size e
    (1/J = 2e, 1/K_axial = e, e = 1e-4), against |delta|/kappa. The dashed line
    is 0.33 exp(-pi x/2).

Usage:
    python3 make_splitting.py              # plot from splitting_data.csv
    python3 make_splitting.py --recompute  # recompute the data (about 10 min)
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

K, K3 = 1.0, 0.75
E3 = np.array([0, 0, 1.0])
DATA = "splitting_data.csv"


# ----------------------------------------------------------------------
# Model
# ----------------------------------------------------------------------
def make_rhs(iJ=0.0, iKa=0.0):
    """Isotropic rod with shear compliance iJ and axial compliance iKa.
    grad_n H = e3 + v, v = (iJ n1, iJ n2, iKa n3)."""
    def rhs(s, y):
        m, n, B = y[:3], y[3:6], y[6:]
        u = np.array([m[0]/K, m[1]/K, m[2]/K3])
        gn = E3 + np.array([iJ*n[0], iJ*n[1], iKa*n[2]])
        return np.concatenate([np.cross(m, u) + np.cross(n, gn),
                               np.cross(n, u) + np.cross(B, gn),
                               np.cross(B, u)])
    return rhs


def jac(rhs, y0, h=1e-7):
    return np.column_stack([(rhs(0, y0 + h*e) - rhs(0, y0 - h*e))/(2*h)
                            for e in np.eye(9)])


def kirchhoff(m3, n3, B3):
    r = np.roots([K, m3, n3, B3])
    nu0 = r[np.argmin(abs(r.imag))].real
    mt = m3 + K*nu0
    T = -B3/nu0
    return nu0, mt, T, np.sqrt(T/K - mt**2/(4*K**2))


def centre_amplitude(m3, n3, B3, e, d0=1e-8):
    """Shoot along the unstable manifold of the straight rod of the perturbed
    system; at the closest return, project the deviation on the centre
    eigenvectors (left-eigenvector projection) and return the largest
    amplitude."""
    rhs = make_rhs(iJ=2*e, iKa=e)
    y0 = np.array([0, 0, m3, 0, 0, n3, 0, 0, B3], float)
    w, V = np.linalg.eig(jac(rhs, y0))
    L = np.linalg.inv(V)
    iu = np.argmax(w.real)
    ic = [i for i in range(9) if abs(w[i].real) < 1e-6 and w[i].imag > 1e-4]
    v = V[:, iu].real
    v /= np.linalg.norm(v)
    S = 2.2*np.log(1/d0)/w[iu].real + 10
    sol = solve_ivp(rhs, [0, S], y0 + d0*v, rtol=1e-12, atol=1e-15, dense_output=True)
    ss = np.linspace(0, S, int(S*400))
    Y = sol.sol(ss).T
    d = np.linalg.norm(Y - y0, axis=1)
    k = np.argmax(d > 0.5*d.max())
    j = k + np.argmin(d[k:])
    dy = Y[j] - y0
    return max(abs(L[i] @ dy)*np.linalg.norm(V[:, i]) for i in ic)


def recompute():
    e = 1e-4
    paths = [(m, 1.0, -0.3) for m in np.linspace(0.6, 2.15, 9)] + \
            [(m, 1.0, 0.3) for m in [0.8, 1.24, 1.68, 2.0, 2.12, 2.4, 2.56, 2.8, 3.0, 3.4]]
    with open(DATA, "w") as f:
        f.write("# centre-mode amplitude A of the perturbed unstable orbit on return, "
                "isotropic extensibility 1/J=2e, 1/Ka=e, e=1e-4; K=1, K3=0.75\n")
        f.write("m3,n3,B3,kappa,delta,A_over_e\n")
        for (m3, n3, B3) in paths:
            nu0, mt, T, kap = kirchhoff(m3, n3, B3)
            delta = nu0 + mt/(2*K)
            A = centre_amplitude(m3, n3, B3, e)/e
            print("m3=%.3f B3=%+.1f |delta|/kappa=%.3f A/e=%.4e" % (m3, B3, abs(delta)/kap, A))
            f.write("%.10g,%.10g,%.10g,%.10g,%.10g,%.10g\n" % (m3, n3, B3, kap, delta, A))


# ----------------------------------------------------------------------
# Figure
# ----------------------------------------------------------------------
def depressed(m3, n3, B3):
    a = (K*n3 - m3**2/3)/K**2
    b = (B3*K**2 - K*m3*n3/3 + 2*m3**3/27)/K**3
    return a, b


def ratio_field(a, b):
    """|delta|/kappa = 3|x0|/sqrt(3x0^2+4a) where Delta<0, NaN elsewhere."""
    out = np.full(a.shape, np.nan)
    neg = 4*a**3 + 27*b**2 > 0
    # real root of x^3 + a x + b (Cardano, valid when 4a^3+27b^2 > 0)
    q = np.sqrt(np.where(neg, b**2/4 + a**3/27, 0))
    x0 = np.cbrt(-b/2 + q) + np.cbrt(-b/2 - q)
    with np.errstate(invalid="ignore"):
        out[neg] = (3*abs(x0)/np.sqrt(3*x0**2 + 4*a))[neg]
    return out


def make_figure(fname="splitting"):
    plt.rcParams.update({
        "font.size": 8.5,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#555", "axes.labelcolor": "#222",
        "xtick.color": "#555", "ytick.color": "#555",
    })
    fig, ax = plt.subplots(1, 2, figsize=(9.6, 3.6), constrained_layout=True)

    # (a)
    A_, B_ = np.meshgrid(np.linspace(-1.2, 1.2, 600), np.linspace(-0.6, 0.6, 600))
    R = ratio_field(A_, B_)
    cf = ax[0].contourf(A_, B_, np.minimum(R, 6), levels=np.linspace(0, 6, 13),
                        cmap="Blues")
    ax[0].contourf(A_, B_, (4*A_**3 + 27*B_**2 < 0).astype(float), levels=[0.5, 1.5],
                   colors=["#e4e4e4"])
    cb = fig.colorbar(cf, ax=ax[0], shrink=0.9)
    cb.set_label(r"$|\delta|/\kappa$ (capped at 6)")
    ax[0].contour(A_, B_, R, levels=[np.sqrt(3)], colors="#555", linewidths=0.6,
                  linestyles=":")
    t = np.linspace(0, 1.2, 300)                      # fold edges: a = -t, b = +-2 (t/3)^{3/2}
    for sgn in (1, -1):
        ax[0].plot(-t, sgn*2*(t/3)**1.5, color="#222", lw=1.6)
    ax[0].plot([0, 1.2], [0, 0], color="#f47230", lw=2, label=r"exact resonance $b=0$")
    ax[0].plot(0, 0, "o", color="#222", ms=5)
    ax[0].annotate("cusp", (0, 0), (-0.55, 0.42), fontsize=8, color="#444",
                   arrowprops=dict(arrowstyle="-", color="#888", lw=0.8))
    ax[0].text(-1.1, 0.02, r"$\Delta>0$", fontsize=8, color="#333")
    for B3, c in [(-0.3, "#257de0"), (0.3, "#00b894")]:
        m = np.linspace(0.3, 3.5, 200)
        a, b = depressed(m, 1.0, B3)
        ax[0].plot(a, b, color=c, lw=1.4, ls="--", label=r"path $B_3=%+.1f$" % B3)
    ax[0].set(xlim=(-1.2, 1.2), ylim=(-0.6, 0.6), xlabel=r"$a$", ylabel=r"$b$")
    ax[0].legend(frameon=False, fontsize=7.5, loc="lower right")
    ax[0].set_title(r"(a) $c/K=x^3+ax+b$; grey: $\Delta>0$", fontsize=8.5, loc="left")

    # (b)
    D = np.genfromtxt(DATA, delimiter=",", comments="#", skip_header=2)
    m3, n3, B3, kap, delta, Ae = D.T
    x = abs(delta)/kap
    for b, c in [(-0.3, "#257de0"), (0.3, "#00b894")]:
        s = np.isclose(B3, b)
        ax[1].semilogy(x[s], Ae[s], "o", color=c, ms=5, label=r"$B_3=%+.1f$, $n_3=1$" % b)
    xx = np.linspace(0, 11, 200)
    ax[1].semilogy(xx, 0.33*np.exp(-np.pi*xx/2), "--", color="#555", lw=1,
                   label=r"$0.33\,e^{-\pi x/2}$")
    ax[1].set(xlabel=r"$x=|\delta|/\kappa$", ylabel=r"centre amplitude / $\varepsilon$",
              xlim=(0, 11), ylim=(1e-6, 5))
    ax[1].grid(color="#eee", lw=0.6)
    ax[1].legend(frameon=False, fontsize=7.5)
    ax[1].set_title("(b) breakup under isotropic extensibility", fontsize=8.5, loc="left")

    fig.savefig(fname + ".pdf")
    fig.savefig(fname + ".png", dpi=150)
    print("wrote %s.pdf, %s.png" % (fname, fname))


if __name__ == "__main__":
    if "--recompute" in sys.argv:
        recompute()
    make_figure()
