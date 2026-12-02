#!/usr/bin/env python3
"""
Limit of the splitting prefactor C = |g_perp|/eps * exp(pi x/2) at the threshold (kappa -> 0) along
n3 = 1, B3 = -0.3 (see splitting_prefactor.py for the formula g = eps R(S) int R^T F ds).

splitting_prefactor.g_vector integrates the orbit outward from the apex, where errors grow like
exp(kappa |s|); that limits it to x below ~8.  Here the orbit is integrated from the rod along its unstable
manifold to the reversible point (stable), the second half is its reflection y(T0 + s) = R_a y(T0 - s), and
R and the integral are evaluated along that tabulated orbit.  Reproduces g_vector (6.746234, 7.586594,
7.623381 at m3 = 1, 2, 2.1) and is accurate up to x ~ 11 (kappa >= 0.13), where |g_perp| reaches the
round-off floor.

Usage: python3 splitting_prefactor_limit.py   (about 15 min)
"""
import sys, numpy as np
sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
import splitting_prefactor as P
import reversible_shooting as R
from scipy.integrate import solve_ivp
from scipy.optimize import root
hat, E3, K, K3 = P.hat, P.E3, P.K, P.K3

def C_stable(m3, d0=1e-11, verbose=False):
    nu0, mt, T, kap = P.kirchhoff(m3, 1.0, -0.3)
    x = abs(nu0 + mt/(2*K))/kap
    rodv = np.array([0, 0, m3, 0, 0, 1.0, 0, 0, -0.3])
    S = R.Shooter(R.Rod(0.0), rodv, 0.0, d0=d0, phase_ref=3)
    Tg = np.log(1/d0)/kap + 2.0
    sol = S.rod.flow(S.start(0.0), Tg + 15/kap, dense_output=True)
    ts = np.linspace(Tg - 5/kap, Tg + 10/kap, 6000)
    sg = [S.sigma(sol.sol(t)) if np.linalg.norm(sol.sol(t) - rodv) > 0.3*np.linalg.norm(P.apex_state(m3, 1.0, -0.3) - rodv) else np.inf for t in ts]
    k = int(np.argmin(sg)); T0, a0 = ts[k], S.best_angle(sol.sol(ts[k]))
    r = root(lambda z: S.residual([0.0, z[0], z[1]])[:2], [T0, a0], method="hybr", options=dict(xtol=1e-14))
    T0, a0 = r.x
    G = S.residual([0.0, T0, a0])
    half = S.rod.flow(S.start(0.0), T0, dense_output=True)
    Rf = R.reflect(a0)
    y_of = lambda s: half.sol(s) if s <= T0 else Rf @ half.sol(2*T0 - s)
    def F(y):
        n, B = y[3:6], y[6:]
        return np.cross(n + B/nu0, np.array([2*n[0], 2*n[1], n[2]]))
    def rhs(s, z):
        y = y_of(s); Rm = z[:9].reshape(3, 3)
        a = nu0*E3 + y[:3]/K + (1/K3 - 1/K)*y[2]*E3
        return np.concatenate([(-hat(a) @ Rm).ravel(), Rm.T @ F(y)])
    z = solve_ivp(rhs, [0, 2*T0], np.r_[np.eye(3).ravel(), np.zeros(3)], method="DOP853",
                  rtol=1e-12, atol=1e-15).y[:, -1]
    g = z[:9].reshape(3, 3) @ z[9:]
    C = np.hypot(*g[:2])*np.exp(np.pi*x/2)
    if verbose:
        print("  m3 %.4f T0 %.3f |G| %.1e  |g_perp| %.3e" % (m3, T0, np.max(abs(G)), np.hypot(*g[:2])))
    return kap, x, C

if __name__ == "__main__":
    from scipy.optimize import brentq
    kap_of = lambda m: P.kirchhoff(m, 1.0, -0.3)[3]
    rows = []
    for k in [0.5, 0.4, 0.3, 0.25, 0.2, 0.16, 0.13]:
        m3 = brentq(lambda m: kap_of(m) - k, 1.5, 2.2412)
        kap, x, C = C_stable(m3)
        rows.append((kap, C))
        print("kappa %.4f m3 %.6f x %.3f  C %.6f" % (kap, m3, x, C), flush=True)
    k, C = np.array(rows).T
    for deg in (2, 3):
        s = k <= 0.31
        print("extrapolation, degree %d in kappa (kappa <= 0.3): C(0) = %.4f" % (deg, np.polyfit(k[s], C[s], deg)[-1]))
