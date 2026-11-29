#!/usr/bin/env python3
"""
Homoclinic bifurcation of the straight twisted conducting rod.

Produces bifurcation.pdf (and .png), the figure in the section
"The homoclinic bifurcation" of closed-form-solutions.tex and
conducting-rod-synthesis.tex.

Panels, for K = 1, n3 = 1:
  (a) bifurcation set Delta = 0 in the (m3, B3) plane, parametrised by the
      double root sigma of c(mu) = K mu^3 + m3 mu^2 + n3 mu + B3:
          m3 = -(n3 + 3 K sigma^2) / (2 sigma),  B3 = sigma (K sigma^2 - n3) / 2
      shaded where Delta < 0 (homoclinic orbit exists); dot = cusp (triple root).
  (b) decay rate kappa^2 = T/K - m^2/(4K^2) as a function of m3, for several B3.
      Equivalently kappa = sqrt(-Delta) / (2K |c'(nu0)|).
  (c) apex angle theta_max = arccos(u0), u0 = m^2/(2KT) - 1 (solid), and the
      helix angle theta_c from (1 + cos theta_c)^2 = m^2/(K T) (dotted).

Here nu0 is the real root of c, m = m3 + K nu0 and T = -B3/nu0
(T -> n3 as B3 -> 0).

Usage:  python3 make_bifurcation.py [--check]
        --check also prints the numerical checks quoted in the text.
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

K = 1.0          # bending stiffness
K3 = 0.75        # torsional stiffness (only used in --check)
N3 = 1.0         # axial force of the straight rod
B3_VALUES = [-0.3, 0.0, 0.1, 0.3]
COLOURS = ["#257de0", "#f47230", "#00b894", "#f2a600"]   # colour-blind-checked


# ----------------------------------------------------------------------
# Straight-rod data
# ----------------------------------------------------------------------
def discriminant(m3, n3, B3):
    """Discriminant of c(mu) = K mu^3 + m3 mu^2 + n3 mu + B3."""
    return (m3**2 * n3**2 - 4*K*n3**3 - 4*m3**3*B3
            - 27*K**2*B3**2 + 18*K*m3*n3*B3)


def kirchhoff_data(m3, n3, B3):
    """Return (nu0, m_tilde, T_tilde, kappa^2) for the straight rod.

    For Delta < 0, nu0 is the unique real root of c. Otherwise c has three
    real roots and nu0 is taken as the simple root (the one farthest from
    the other two), which is the continuation across Delta = 0.
    """
    r = np.roots([K, m3, n3, B3])
    if discriminant(m3, n3, B3) < 0:
        nu0 = r[np.argmin(abs(r.imag))].real
    else:
        r = np.sort(r.real)
        gaps = [min(abs(r[i] - r[j]) for j in range(3) if j != i) for i in range(3)]
        nu0 = r[int(np.argmax(gaps))]
    mt = m3 + K*nu0
    T = -B3/nu0 if B3 != 0 else n3          # B3 -> 0 limit: nu0 -> 0, T -> n3
    kappa2 = T/K - mt**2/(4*K**2)
    return nu0, mt, T, kappa2


def homoclinic_curves(ms, n3, B3):
    """kappa, theta_max (deg), theta_c (deg) along m3; NaN where Delta >= 0."""
    kap, tmax, tc = (np.full(ms.shape, np.nan) for _ in range(3))
    for i, m3 in enumerate(ms):
        if discriminant(m3, n3, B3) < 0:
            _, mt, T, k2 = kirchhoff_data(m3, n3, B3)
            u0 = mt**2/(2*K*T) - 1
            kap[i] = np.sqrt(k2)
            tmax[i] = np.degrees(np.arccos(u0))
            tc[i] = np.degrees(np.arccos(np.sqrt(mt**2/(K*T)) - 1))
    return kap, tmax, tc


# ----------------------------------------------------------------------
# Figure
# ----------------------------------------------------------------------
def make_figure(fname="bifurcation"):
    plt.rcParams.update({
        "font.size": 8.5,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#555", "axes.labelcolor": "#222",
        "xtick.color": "#555", "ytick.color": "#555",
    })
    fig, ax = plt.subplots(1, 3, figsize=(9.6, 3.3), constrained_layout=True)

    # (a) bifurcation set
    M, B = np.meshgrid(np.linspace(0, 4, 500), np.linspace(-0.4, 0.4, 500))
    ax[0].contourf(M, B, (discriminant(M, N3, B) < 0).astype(float),
                   levels=[0.5, 1.5], colors=["#e6eef8"])
    sig = -np.logspace(-2, 1.5, 4000)                       # sigma < 0  <=>  m3 > 0
    ax[0].plot(-(N3 + 3*K*sig**2)/(2*sig), sig*(K*sig**2 - N3)/2,
               color="#222", lw=1.6)
    cusp = (np.sqrt(3*K*N3), N3**1.5/(3*np.sqrt(3*K)))
    ax[0].plot(*cusp, "o", color="#222", ms=5)
    ax[0].annotate("cusp (triple root)", cusp, (2.2, 0.3), fontsize=8, color="#444",
                   arrowprops=dict(arrowstyle="-", color="#888", lw=0.8))
    for b, c in zip(B3_VALUES, COLOURS):
        ax[0].axhline(b, color=c, lw=1.2, ls="--")
    ax[0].text(0.15, -0.33, r"$\Delta<0$: homoclinic exists", fontsize=8, color="#333")
    ax[0].text(2.9, 0.03, r"$\Delta>0$", fontsize=8, color="#333")
    ax[0].set(xlim=(0, 4), ylim=(-0.4, 0.4), xlabel=r"$m_3$", ylabel=r"$B_3$")
    ax[0].set_title(r"(a) bifurcation set $\Delta=0$, $n_3=1$", fontsize=8.5, loc="left")

    # (b), (c)
    ms = np.linspace(0.5, 4, 3000)
    for b, c in zip(B3_VALUES, COLOURS):
        kap, tmax, tc = homoclinic_curves(ms, N3, b)
        lab = r"$B_3=%+.1f$" % b if b else r"$B_3=0$"
        ax[1].plot(ms, kap, color=c, lw=2, label=lab)
        ax[2].plot(ms, tmax, color=c, lw=2, label=lab)
        ax[2].plot(ms, tc, color=c, lw=1.2, ls=":")
    ax[1].set(xlabel=r"$m_3$", ylabel=r"decay rate $\kappa$", ylim=(0, None))
    ax[1].set_title(r"(b) $\kappa=\sqrt{-\Delta}\,/\,(2K|q(\nu_0)|)$", fontsize=8.5, loc="left")
    ax[2].set(xlabel=r"$m_3$", ylabel="angle to field axis (deg)", ylim=(0, None))
    ax[2].set_title(r"(c) apex $\theta_{\max}$ (solid), helix $\theta_c$ (dotted)",
                    fontsize=8.5, loc="left")
    for a in ax[1:]:
        a.legend(frameon=False, fontsize=7.5)
        a.grid(color="#eee", lw=0.6)
        a.set_xlim(0.5, 4)

    fig.savefig(fname + ".pdf")
    fig.savefig(fname + ".png", dpi=150)
    print("wrote %s.pdf, %s.png" % (fname, fname))


# ----------------------------------------------------------------------
# Optional checks (numbers quoted in the text)
# ----------------------------------------------------------------------
def checks():
    from scipy.optimize import brentq
    from scipy.integrate import solve_ivp

    def crossings(B3, lo=0.0, hi=6.0, n=6000):   # step 6/5999 avoids landing exactly on m3 = 2
        ms = np.linspace(lo, hi, n)
        d = discriminant(ms, N3, B3)
        return [brentq(lambda m: discriminant(m, N3, B3), ms[i], ms[i+1])
                for i in range(n-1) if d[i]*d[i+1] < 0]

    print("\nThresholds (n3 = 1):")
    for b in B3_VALUES:
        print("  B3 = %+.1f : m3 crossings %s" % (b, np.round(crossings(b), 4)))

    print("\nkappa vs sqrt(-Delta)/(2K|c'(nu0)|):")
    for m3, b in [(1.0, 0.3), (1.5, -0.3), (2.2, -0.3)]:
        nu0, mt, T, k2 = kirchhoff_data(m3, N3, b)
        cp = 3*K*nu0**2 + 2*m3*nu0 + N3
        print("  (m3,B3)=(%.1f,%+.1f): %.10f  %.10f"
              % (m3, b, np.sqrt(k2), np.sqrt(-discriminant(m3, N3, b))/(2*K*abs(cp))))

    # 9D body equations
    e3 = np.array([0, 0, 1.0])
    def rhs(s, y):
        m, n, B = y[:3], y[3:6], y[6:]
        u = np.array([m[0]/K, m[1]/K, m[2]/K3])
        return np.concatenate([np.cross(m, u) + np.cross(n, e3),
                               np.cross(n, u) + np.cross(B, e3),
                               np.cross(B, u)])

    def jacobian_eigs(m3, B3, h=1e-6):
        y0 = np.array([0, 0, m3, 0, 0, N3, 0, 0, B3])
        J = np.column_stack([(rhs(0, y0 + h*np.eye(9)[i]) - rhs(0, y0 - h*np.eye(9)[i]))/(2*h)
                             for i in range(9)])
        ev = np.linalg.eigvals(J)
        return np.sort_complex(ev[abs(ev) > 1e-6])

    b = -0.3
    mc = crossings(b)[0]
    print("\nEigenvalue collision, B3 = -0.3, m3c = %.5f:" % mc)
    for dm in (-0.05, -0.005, 0.005):
        print("  m3 = %.4f :" % (mc + dm), np.round(jacobian_eigs(mc + dm, b), 4))

    # 9D integration from the apex near threshold
    m3 = mc - 0.02
    nu0, mt, T, k2 = kirchhoff_data(m3, N3, b)
    kap, u0 = np.sqrt(k2), mt**2/(2*K*T) - 1
    th = np.arccos(u0)
    e = np.array([0, np.sin(th), np.cos(th)])          # field axis in body, psi = 0
    mtil = np.array([0, mt*(1 - np.cos(th))/np.sin(th), mt])
    ntil = T*e
    y0 = np.concatenate([mtil - K*nu0*e3, ntil - nu0*mtil, -nu0*ntil])
    S = 12/kap
    sol = solve_ivp(rhs, [0, S], y0, rtol=1e-12, atol=1e-13, dense_output=True)
    ss = np.linspace(0, S, 400)
    cos_num = -sol.sol(ss)[8]/nu0/T
    err = abs(cos_num - (u0 + (1 - u0)*np.tanh(kap*ss)**2)).max()
    print("\n9D homoclinic near threshold: kappa = %.4f, theta_max = %.2f deg, "
          "max error %.1e" % (kap, np.degrees(th), err))


if __name__ == "__main__":
    make_figure()
    if "--check" in sys.argv:
        checks()
