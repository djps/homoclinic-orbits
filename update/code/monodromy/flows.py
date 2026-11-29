"""Commuting flows of the isotropic magnetic rod and the period lattice of a
Liouville 3-torus on a symplectic leaf.

Flows (X_f = J grad f):
  X_H  : m' = m x u + n x e3,  n' = n x u + B x e3,  B' = B x u
  X_I2 : m' = K B x e3,        n' = B x m,           B' = B x n
  X_m3 : v' = v x e3 for v = m, n, B   (rotation by -t about e3; period 2 pi)
A lattice vector is (T, s, th) with  phi^{m3}_th o phi^{I2}_s o phi^H_T (x) = x.
"""
import numpy as np
from scipy.integrate import solve_ivp

K, K3 = 1.0, 0.75
E3 = np.array([0, 0, 1.0])
AL = 1/K3 - 1/K
RTOL, ATOL = 1e-11, 1e-13


def XH(y):
    m, n, B = y[:3], y[3:6], y[6:]
    u = m/K + AL*m[2]*E3
    return np.concatenate([np.cross(m, u) + np.cross(n, E3),
                           np.cross(n, u) + np.cross(B, E3), np.cross(B, u)])


def XI2(y):
    m, n, B = y[:3], y[3:6], y[6:]
    return np.concatenate([K*np.cross(B, E3), np.cross(B, m), np.cross(B, n)])


def Xm3(y):
    return np.concatenate([np.cross(y[:3], E3), np.cross(y[3:6], E3), np.cross(y[6:], E3)])


def rot(y, th):
    """time-th flow of X_m3: v -> Rz(-th) v."""
    c, s = np.cos(th), np.sin(th)
    R = np.array([[c, s, 0], [-s, c, 0], [0, 0, 1]])
    return np.concatenate([R@y[:3], R@y[3:6], R@y[6:]])


def flow(X, y, t):
    if t == 0:
        return y.copy()
    return solve_ivp(lambda s, z: X(z), [0, t], y, rtol=RTOL, atol=ATOL,
                     method="DOP853").y[:, -1]


def Phi(x, v):
    T, s, th = v
    return rot(flow(XI2, flow(XH, x, T), s), th)


def integrals(y):
    m, n, B = y[:3], y[3:6], y[6:]
    u = m/K + AL*m[2]*E3
    return np.array([0.5*m@u + n[2], m[2], n@m + K*B[2]])


def casimirs(y):
    m, n, B = y[:3], y[3:6], y[6:]
    return np.array([0.5*n@n + m@B, B@n, B@B])


def refine(x, v, tol=1e-10, maxit=12):
    """Gauss-Newton for Phi(x, v) = x in the unknowns v = (T, s, th)."""
    v = np.array(v, float)
    for _ in range(maxit):
        z = Phi(x, v)
        r = z - x
        if np.linalg.norm(r) < tol:
            return v, np.linalg.norm(r)
        J = np.column_stack([XH(z), XI2(z), Xm3(z)])
        dv = np.linalg.lstsq(J, -r, rcond=None)[0]
        v = v + dv
    return v, np.linalg.norm(Phi(x, v) - x)


def near_returns(x, tmax, n=20000, thresh=0.05):
    """Times t at which phi^H_t(x) is close to the twist circle of x."""
    sol = solve_ivp(lambda s, z: XH(z), [0, tmax], x, rtol=RTOL, atol=ATOL,
                    method="DOP853", dense_output=True)
    ts = np.linspace(0, tmax, n)
    out = []
    best = []
    for t in ts[1:]:
        z = sol.sol(t)
        # min over th of |rot(z, th) - x|: rot acts on the (1,2)-components
        a = sum(z[3*k]*x[3*k] + z[3*k+1]*x[3*k+1] for k in range(3))
        b = sum(z[3*k+1]*x[3*k] - z[3*k]*x[3*k+1] for k in range(3))
        th = np.arctan2(b, a)      # maximises the projection
        d = np.linalg.norm(rot(z, th) - x)
        best.append((t, th, d))
    best = np.array(best)
    d = best[:, 2]
    idx = [i for i in range(1, len(d)-1) if d[i] < d[i-1] and d[i] <= d[i+1] and d[i] < thresh]
    return best[idx]
