#!/usr/bin/env python3
"""
Phase portrait of the reduced one-degree-of-freedom system on the
Kirchhoff manifold M_{nu0} of the conducting rod.

Produces phase.pdf (and .png), the phase-portrait figure in
closed-form-solutions.tex and conducting-rod-synthesis.tex.

Reduced Hamiltonian, with p_phi = p_psi = m (orbits through the straight rod):
    (1/2) K theta'^2 + V(theta) = E,
    V(theta) = m^2/(2K) * (1 - cos theta)/(1 + cos theta) + T cos theta.
Straight rod (m3, n3, B3) = (1, 1, 0.3), K = 1, K3 = 3/4. With nu0 the real
root of c(mu) = K mu^3 + m3 mu^2 + n3 mu + B3:
    m = m3 + K nu0,  T = -B3 / nu0,  kappa^2 = T/K - m^2/(4K^2).
These give nu0 = -0.3941, m = 0.6059, T = 0.7612, kappa = 0.8182.

Plotted:
  - grey level curves of the energy;
  - the homoclinic level E = T in blue, with the closed form
        cos theta = u0 + (1 - u0) tanh^2(kappa s),  u0 = m^2/(2KT) - 1;
  - the helices (centres), (1 + cos theta_c)^2 = m^2/(K T), as crosses;
  - open circles: samples from integrating the full nine-dimensional
    equations, on the homoclinic orbit and on one libration inside it,
    mapped to (theta, theta') through the Kirchhoff variables.

Usage:  python3 make_phase.py [--check]
"""
import sys
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

K, K3 = 1.0, 0.75
M3, N3, B3 = 1.0, 1.0, 0.3

# ----------------------------------------------------------------------
# Kirchhoff data of the straight rod
# ----------------------------------------------------------------------
r = np.roots([K, M3, N3, B3])
NU0 = r[np.argmin(abs(r.imag))].real
MT = M3 + K*NU0
TT = -B3/NU0
KAP = np.sqrt(TT/K - MT**2/(4*K**2))
U0 = MT**2/(2*K*TT) - 1
TH_MAX = np.arccos(U0)
TH_C = np.arccos(np.sqrt(MT**2/(K*TT)) - 1)


def V(th):
    c = np.cos(th)
    return MT**2/(2*K)*(1 - c)/(1 + c) + TT*c


def energy(th, thd):
    return 0.5*K*thd**2 + V(th)


# ----------------------------------------------------------------------
# Full nine-dimensional body equations
# ----------------------------------------------------------------------
E3 = np.array([0, 0, 1.0])


def rhs(s, y):
    m, n, B = y[:3], y[3:6], y[6:]
    u = np.array([m[0]/K, m[1]/K, m[2]/K3])
    return np.concatenate([np.cross(m, u) + np.cross(n, E3),
                           np.cross(n, u) + np.cross(B, E3),
                           np.cross(B, u)])


def initial_point(th):
    """Point of M_{nu0} with theta = th, theta' = 0 and p_phi = p_psi = m.

    Body field axis e = (0, sin th, cos th) (Landau angles, psi = 0);
    Kirchhoff moment m~ = (0, (m - m cos th)/sin th, m); force n~ = T e.
    Then m = m~ - K nu0 e3, n = n~ - nu0 m~, B = -nu0 n~.
    """
    e = np.array([0, np.sin(th), np.cos(th)])
    mtil = np.array([0, MT*(1 - np.cos(th))/np.sin(th), MT])
    ntil = TT*e
    return np.concatenate([mtil - K*NU0*E3, ntil - NU0*mtil, -NU0*ntil])


def to_reduced(y):
    """Map 9D states (columns of y) to (theta, theta').

    cos theta = n~_3 / T with n~ = -B/nu0; theta' from the B equation,
    (cos theta)' = -(B x u)_3 / (nu0 T).
    """
    B = y[6:9]
    m = y[0:3]
    u = np.vstack([m[0]/K, m[1]/K, m[2]/K3])
    c = -B[2]/(NU0*TT)
    cdot = -np.cross(B.T, u.T)[:, 2]/(NU0*TT)
    th = np.arccos(np.clip(c, -1, 1))
    thd = -cdot/np.sin(th)
    return th, thd


def sample_orbit(th0, s_end, n):
    sol = solve_ivp(rhs, [0, s_end], initial_point(th0),
                    rtol=1e-12, atol=1e-13, dense_output=True)
    return sol, np.linspace(0, s_end, n)


# ----------------------------------------------------------------------
# Figure
# ----------------------------------------------------------------------
def make_figure(fname="phase"):
    plt.rcParams.update({
        "font.size": 9,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "#555", "axes.labelcolor": "#222",
        "xtick.color": "#555", "ytick.color": "#555",
    })
    fig, ax = plt.subplots(figsize=(6.4, 4.2), constrained_layout=True)

    th = np.linspace(-2.9, 2.9, 700)
    thd = np.linspace(-2.2, 2.2, 600)
    TH, THD = np.meshgrid(th, thd)
    E = energy(TH, THD)
    levels = np.concatenate([np.linspace(V(TH_C) + 0.01, TT - 0.01, 5),
                             np.linspace(TT + 0.05, 3.0, 9)])
    ax.contour(TH, THD, E, levels=levels, colors="#b0b0b0", linewidths=0.7)
    th_lib = 0.5*(TH_C + TH_MAX)          # libration sampled below
    ax.contour(TH, THD, E, levels=[V(th_lib)], colors="#555", linewidths=0.9)

    # homoclinic orbit, closed form (both signs of theta and theta')
    s = np.linspace(-8/KAP, 8/KAP, 2000)
    c = U0 + (1 - U0)*np.tanh(KAP*s)**2
    th_h = np.arccos(c)
    thd_h = np.sqrt(np.maximum(2*(TT - V(th_h))/K, 0))
    for sx in (1, -1):
        for sy in (1, -1):
            ax.plot(sx*th_h, sy*thd_h, color="#257de0", lw=2,
                    label="homoclinic $E=\\tilde T$" if sx == sy == 1 else None)

    # helices and straight rod
    ax.plot([TH_C, -TH_C], [0, 0], "x", color="#222", ms=7, mew=1.5, label="helices")
    ax.plot([0], [0], "o", color="#222", ms=4, label="straight rod (saddle)")

    # 9D samples: homoclinic (from apex) and one libration
    sol, ss = sample_orbit(TH_MAX, 6/KAP, 28)
    t9, td9 = to_reduced(sol.sol(ss))
    ax.plot(t9, td9, "o", mfc="none", mec="#222", ms=5, mew=0.9,
            label="9D integration")
    sol, ss = sample_orbit(th_lib, 8.0, 40)
    t9, td9 = to_reduced(sol.sol(ss))
    ax.plot(t9, td9, "o", mfc="none", mec="#222", ms=5, mew=0.9)

    ax.set(xlim=(-2.9, 2.9), ylim=(-2.2, 2.2),
           xlabel=r"$\theta$", ylabel=r"$\theta'$")
    ax.axhline(0, color="#ddd", lw=0.6, zorder=0)
    ax.axvline(0, color="#ddd", lw=0.6, zorder=0)
    ax.legend(frameon=False, fontsize=8, loc="upper right")
    fig.savefig(fname + ".pdf")
    fig.savefig(fname + ".png", dpi=150)
    print("wrote %s.pdf, %s.png" % (fname, fname))


def checks():
    print("nu0 = %.4f, m~ = %.4f, T~ = %.4f, kappa = %.4f"
          % (NU0, MT, TT, KAP))
    print("theta_max = %.4f, theta_c = %.4f" % (TH_MAX, TH_C))
    sol, ss = sample_orbit(TH_MAX, 8.0, 400)
    th, _ = to_reduced(sol.sol(ss))
    err = abs(np.cos(th) - (U0 + (1 - U0)*np.tanh(KAP*ss)**2)).max()
    print("9D vs closed-form homoclinic, 0 <= s <= 8: max error %.1e" % err)
    sol, ss = sample_orbit(0.5*(TH_C + TH_MAX), 8.0, 400)
    th, thd = to_reduced(sol.sol(ss))
    e = energy(th, thd)
    print("libration: energy drift %.1e" % (e.max() - e.min()))


if __name__ == "__main__":
    make_figure()
    if "--check" in sys.argv:
        checks()
