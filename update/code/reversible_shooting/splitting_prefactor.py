#!/usr/bin/env python3
"""First-order splitting of the straight rod's homoclinic orbit under extensibility,
and its prefactor near the Hamiltonian--Hopf threshold (origin of the constant 7.6).

Model (body variables, K = 1, K3 = 3/4): y = (m, n, B), perturbation
1/K_a = eps (axial), 1/J = 2 eps (shear), so grad_n H = e3 + eps v, v = (2 n1, 2 n2, n3).

On the unperturbed homoclinic orbit the Lax vector Gamma(nu0) vanishes (Kirchhoff manifold).
To first order in eps it obeys
    g' = g x a(s) + eps F(s),   a = nu0 e3 + u,   F = (n + B/nu0) x v,
so with R' = -hat(a) R the miss after the excursion is
    g = eps R(S) int_{-S}^{S} R(s)^T F(gamma(s)) ds            (eq. gformula),
and |g_perp| = |(g_1, g_2)| measures the splitting in the spectator direction.

The splitting law is |g_perp| ~ C eps exp(-pi |eta| / (2 kappa)), eta = nu0 - sigma the
detuning, kappa the decay rate.  This script evaluates |g_perp|/eps along the path
n3 = 1, B3 = -0.3, m3 = 0.6 ... 2.2 (thesis variables: m = m3, lambda = -0.3/m3), towards
the threshold lambda_-(m), and prints the prefactor C = |g_perp|/eps * exp(pi x/2),
x = |eta|/kappa.  C rises from 6.2 to 7.64 and levels off at about 7.6 as kappa -> 0.

Usage: python3 splitting_prefactor.py            (the table; about a minute)
       python3 splitting_prefactor.py --check    (also compare with direct shooting at eps = 1e-4)
"""
import sys
import numpy as np
from scipy.integrate import solve_ivp

K, K3 = 1.0, 0.75
E3 = np.array([0, 0, 1.0])


def hat(v):
    return np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]])


def make_rhs(iJ=0.0, iKa=0.0):
    def rhs(s, y):
        m, n, B = y[:3], y[3:6], y[6:]
        u = np.array([m[0]/K, m[1]/K, m[2]/K3])
        gn = E3 + np.array([iJ*n[0], iJ*n[1], iKa*n[2]])
        return np.concatenate([np.cross(m, u) + np.cross(n, gn),
                               np.cross(n, u) + np.cross(B, gn), np.cross(B, u)])
    return rhs


def kirchhoff(m3, n3, B3):
    """Real root nu0 of c(mu) = K mu^3 + m3 mu^2 + n3 mu + B3, effective twist and tension, decay rate."""
    r = np.roots([K, m3, n3, B3])
    nu0 = r[np.argmin(abs(r.imag))].real
    mt = m3 + K*nu0
    T = -B3/nu0
    kap = np.sqrt(T/K - mt**2/(4*K**2))
    return nu0, mt, T, kap


def apex_state(m3, n3, B3):
    """Unperturbed homoclinic orbit (Theorem hom) at its apex."""
    nu0, mt, T, kap = kirchhoff(m3, n3, B3)
    u0 = mt**2/(2*K*T) - 1
    th = np.arccos(u0)
    e = np.array([0, np.sin(th), np.cos(th)])
    mtil = np.array([0, mt*(1 - np.cos(th))/np.sin(th), mt])
    ntil = T*e
    return np.concatenate([mtil - K*nu0*E3, ntil - nu0*mtil, -nu0*ntil])


def g_vector(m3, n3, B3, S=None):
    """g(+S)/eps = R(S) int_{-S}^{S} R^T F ds along the unperturbed homoclinic orbit."""
    nu0, mt, T, kap = kirchhoff(m3, n3, B3)
    S = S or 16/kap
    rhs0 = make_rhs()

    def F(y):
        n, B = y[3:6], y[6:]
        v = np.array([2*n[0], 2*n[1], n[2]])
        return np.cross(n + B/nu0, v)

    def full(s, z):
        y = z[:9]; R = z[9:18].reshape(3, 3)
        u = y[:3]/K + (1/K3 - 1/K)*y[2]*E3
        a = nu0*E3 + u
        return np.concatenate([rhs0(s, y), (-hat(a) @ R).ravel(), R.T @ F(y)])

    z0 = np.concatenate([apex_state(m3, n3, B3), np.eye(3).ravel(), np.zeros(3)])
    fw = solve_ivp(full, [0, S], z0, rtol=1e-11, atol=1e-13).y[:, -1]
    bw = solve_ivp(full, [0, -S], z0, rtol=1e-11, atol=1e-13).y[:, -1]
    return fw[9:18].reshape(3, 3) @ (fw[18:21] - bw[18:21])


def shoot_gamma(m3, n3, B3, e=1e-4, d0=1e-8):
    """Direct check: |Gamma_perp(nu0)|/eps at the closest return of the perturbed unstable manifold."""
    rhs = make_rhs(iJ=2*e, iKa=e)
    y0 = np.array([0, 0, m3, 0, 0, n3, 0, 0, B3], float)
    nu0 = kirchhoff(m3, n3, B3)[0]
    J = np.column_stack([(rhs(0, y0 + 1e-7*q) - rhs(0, y0 - 1e-7*q))/2e-7 for q in np.eye(9)])
    w, V = np.linalg.eig(J); iu = np.argmax(w.real)
    v = V[:, iu].real; v /= np.linalg.norm(v)
    Sx = 2.2*np.log(1/d0)/w[iu].real + 10
    sol = solve_ivp(rhs, [0, Sx], y0 + d0*v, rtol=1e-12, atol=1e-15, dense_output=True)
    ss = np.linspace(0, Sx, int(Sx*400)); Y = sol.sol(ss).T
    d = np.linalg.norm(Y - y0, axis=1); k = np.argmax(d > 0.5*d.max()); j = k + np.argmin(d[k:])
    y = Y[j]; G = K*nu0*E3 + y[:3] + y[3:6]/nu0 + y[6:]/nu0**2
    return np.linalg.norm(G[:2])/e


if __name__ == "__main__":
    n3, B3 = 1.0, -0.3
    print(" m3 = m   lambda    kappa      x=|eta|/kappa   |g_perp|/eps   C = |g_perp|/eps e^{pi x/2}")
    rows = []
    for m3 in np.linspace(0.6, 2.2, 17):
        nu0, mt, T, kap = kirchhoff(m3, n3, B3)
        if not np.isfinite(kap) or kap < 0.04:
            continue
        sigma = -mt/(2*K)                       # real part of the complex pair of roots
        x = abs(nu0 - sigma)/kap
        g = np.linalg.norm(g_vector(m3, n3, B3)[:2])
        C = g*np.exp(np.pi*x/2)
        rows.append((m3, x, g, C))
        print("%5.2f   %+.4f   %.4f   %10.3f      %.4e     %.3f" % (m3, B3/(m3*n3), kap, x, g, C), flush=True)
    r = np.array(rows)
    slope, icpt = np.polyfit(r[:, 1], np.log(r[:, 2]), 1)
    print("log-linear fit over the whole path: exponent %.3f (pi/2 = %.3f), prefactor %.2f" % (-slope, np.pi/2, np.exp(icpt)))
    if "--check" in sys.argv:
        for (m3, b3) in [(1.0, -0.3), (1.762, -0.3)]:
            print("check (m3, B3) = (%.3f, %+.1f): formula %.6e, shooting %.6e" %
                  (m3, b3, np.linalg.norm(g_vector(m3, 1.0, b3)[:2]), shoot_gamma(m3, 1.0, b3)))
