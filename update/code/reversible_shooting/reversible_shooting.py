"""
Reversible shooting for homoclinic orbits of the conducting rod (body variables).

State y = (m, n, B) in R^9, Lie--Poisson flow y' = X_H(y) of the twisted-top bracket.
Perturbation: isotropic extensibility/shear, H = H0 + (iJ(n1^2+n2^2) + iKa n3^2)/2.
Twist symmetry Q_a (rotation of the first two components of m, n, B) and the
reversor R (sign change of the first components, s -> -s) give the family of
reversors R_a = Q_a R Q_-a.  Fix(R_a) = {m.u_a = n.u_a = B.u_a = 0}.

Homoclinic orbit to a relative equilibrium y_h (helix, rotation rate c):
    start  y(0) = y_h + d0 Re(e^{i delta} v),   v = unstable eigenvector of X_H - c X_m3,
    unknowns (delta, T, a),  residual  G = (m(T).u_a, n(T).u_a, B(T).u_a).
G = 0 means the orbit hits Fix(R_a), so by reversibility it returns to the helix's
twist orbit.  Three equations, three unknowns: transversal zeros are robust.
For the straight rod (fixed by Q) delta is a symmetry direction and the same
problem has a one-dimensional kernel: there the homoclinic orbit is not robust.
"""
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import least_squares, root

K, K3 = 1.0, 0.75
E3 = np.array([0.0, 0.0, 1.0])

class Rod:
    def __init__(self, eps=0.0, iJ=None, iKa=None, K=K, K3=K3):
        self.K, self.K3 = K, K3
        self.iJ = 2*eps if iJ is None else iJ
        self.iKa = eps if iKa is None else iKa

    @classmethod
    def thesis(cls, eps):
        """Perturbation of the thesis / Fortran `shooting/` code (xepsilon, gamma = sigma = 0).
        This is isotropic compliance 1/J = 1/K_a = eps, which leaves the moment equation
        unperturbed. It matches USRFUN_N to rounding error under the map
        n = x(1:3), m = M x(4:6), B = M lambda (-d2, d1, d3), s = s_F / M
        (see test_reversible_shooting.py)."""
        return cls(iJ=eps, iKa=eps)

    def rhs(self, s, y):
        m, n, B = y[:3], y[3:6], y[6:]
        u = np.array([m[0]/self.K, m[1]/self.K, m[2]/self.K3])
        g = E3 + np.array([self.iJ*n[0], self.iJ*n[1], self.iKa*n[2]])
        return np.concatenate([np.cross(m, u) + np.cross(n, g),
                               np.cross(n, u) + np.cross(B, g), np.cross(B, u)])

    def H(self, y):
        m, n = y[:3], y[3:6]
        return (m[0]**2/(2*self.K) + m[1]**2/(2*self.K) + m[2]**2/(2*self.K3) + n[2]
                + 0.5*(self.iJ*(n[0]**2 + n[1]**2) + self.iKa*n[2]**2))

    def flow(self, y0, S, **kw):
        return solve_ivp(self.rhs, [0, S], y0, method="DOP853", rtol=1e-12, atol=1e-13, **kw)


def Xm3(y):
    """Hamiltonian vector field of m3: infinitesimal twist."""
    return np.concatenate([np.cross(y[:3], E3), np.cross(y[3:6], E3), np.cross(y[6:], E3)])


def twist(y, a):
    c, s = np.cos(a), np.sin(a)
    R = np.array([[c, -s, 0], [s, c, 0], [0, 0, 1]])
    return np.concatenate([R@y[:3], R@y[3:6], R@y[6:]])


def casimirs(y):
    m, n, B = y[:3], y[3:6], y[6:]
    return np.array([0.5*n@n + m@B, B@n, B@B])


def jac(f, y, h=1e-7):
    return np.column_stack([(f(y + h*e) - f(y - h*e))/(2*h) for e in np.eye(len(y))])


# ---------------------------------------------------------------- equilibria
def helix_state(p, r, w):
    """Integrable helix (Prop. helix): roots of mu^2 - 2p mu + r, vector w."""
    w = np.asarray(w, float)
    return np.concatenate([w - 2*K*p*E3, K*r*E3 - 2*p*w, r*w])


def small_helix(m3, n3, B3, w1):
    """Small focus-focus helix of amplitude w1 near the straight rod (m3,n3,B3)."""
    r = np.roots([K, m3, n3, B3])
    nu0 = r[np.argmin(abs(r.imag))].real
    z = r[np.argmax(r.imag)]
    return helix_state(z.real, abs(z)**2, [w1, 0.0, -K*nu0])


def relative_equilibrium(rod, y0):
    """Continue a helix y0 to the perturbed rod at fixed Casimirs and m3."""
    C0, m30 = casimirs(y0), y0[2]
    # initial rate: solve X_H(y0) = c X_m3(y0) in least squares
    X = Xm3(y0)
    c0 = rod.rhs(0, y0)@X/(X@X)
    def res(z):
        y, c = z[:9], z[9]
        return np.concatenate([rod.rhs(0, y) - c*Xm3(y), casimirs(y) - C0, [y[2] - m30, y[1]]])
    sol = least_squares(res, np.r_[y0, c0], xtol=1e-15, ftol=1e-15, gtol=1e-15)
    assert np.max(abs(sol.fun)) < 1e-11, sol.fun
    return sol.x[:9], sol.x[9]


def unstable_direction(rod, yh, c):
    """Leading unstable eigenpair of X_H - c X_m3 at the relative equilibrium."""
    J = jac(lambda y: rod.rhs(0, y) - c*Xm3(y), yh)
    w, V = np.linalg.eig(J)
    k = max(range(9), key=lambda i: (w[i].real, w[i].imag))
    v = V[:, k]
    return w[k], v/np.linalg.norm(v)


# ---------------------------------------------------------------- shooting
class Shooter:
    def __init__(self, rod, yh, c, d0=1e-6, phase_ref=None):
        """phase_ref: index of the eigenvector component made real and positive, so
        that delta varies continuously along a family (needed for continuation;
        None keeps numpy's arbitrary phase, as used for the stored examples)."""
        self.rod, self.yh, self.c, self.d0 = rod, yh, c, d0
        self.lam, self.v = unstable_direction(rod, yh, c)
        if phase_ref is not None:
            self.v = self.v * abs(self.v[phase_ref]) / self.v[phase_ref]

    def start(self, delta):
        return self.yh + self.d0*(np.exp(1j*delta)*self.v).real

    def residual(self, z):
        delta, T, a = z
        y = self.rod.flow(self.start(delta), T).y[:, -1]
        u = np.array([np.cos(a), np.sin(a)])
        return np.array([y[0:2]@u, y[3:5]@u, y[6:8]@u])

    def sigma(self, y):
        """Distance-like measure to the union of Fix(R_a): smallest singular
        value of the 3x2 matrix of transverse components."""
        M = np.array([y[0:2], y[3:5], y[6:8]])
        return np.linalg.svd(M, compute_uv=False)[-1]

    def best_angle(self, y):
        M = np.array([y[0:2], y[3:5], y[6:8]])
        u = np.linalg.svd(M)[2][-1]
        return np.arctan2(u[1], u[0])

    def guesses(self, deltas, Tmax, excursion=0.3, nT=4000):
        """Candidates: local minima of sigma along each departing orbit, taken
        only while the orbit is far from the helix twist orbit."""
        out = []
        for d in deltas:
            sol = self.rod.flow(self.start(d), Tmax, dense_output=True)
            ts = np.linspace(0, Tmax, nT)
            Y = sol.sol(ts).T
            far = np.array([orbit_distance(y, self.yh) for y in Y]) > excursion
            sg = np.array([self.sigma(y) for y in Y])
            for i in range(1, nT - 1):
                if far[i] and sg[i] < sg[i-1] and sg[i] <= sg[i+1]:
                    out.append((sg[i], d, ts[i], self.best_angle(Y[i])))
        return sorted(out)

    def solve(self, z0):
        s = root(self.residual, z0, method="hybr", options=dict(xtol=1e-13))
        J = jac(self.residual, s.x, h=1e-6)
        return s.x, np.max(abs(s.fun)), np.linalg.svd(J, compute_uv=False)


def orbit_distance(y, yh):
    """Distance from y to the twist orbit {Q_a yh}."""
    a = np.arctan2(sum(y[3*k+1]*yh[3*k] - y[3*k]*yh[3*k+1] for k in range(3)),
                   sum(y[3*k]*yh[3*k] + y[3*k+1]*yh[3*k+1] for k in range(3)))
    return np.linalg.norm(twist(yh, a) - y)


# ---------------------------------------------------------------- diagnostics
def reflect(a):
    """Linear map of the reversor R_a on R^9 (negates components along u_a)."""
    u = np.array([np.cos(a), np.sin(a), 0.0])
    return np.kron(np.eye(3), np.eye(3) - 2*np.outer(u, u))


def transversality(S, z, h=1e-6):
    """Singular values of [X_H, X_m3, dy/d delta, R_a dy/d delta] at y(T), projected
    onto the common level set of the Casimirs, H and m3 (columns normalised).
    The smallest is zero iff W^u and W^s of the helix's twist orbit are
    tangent along the orbit; positive means a transversal homoclinic orbit."""
    d, T, a = z
    yT = lambda dd: S.rod.flow(S.start(dd), T).y[:, -1]
    p = yT(d)
    td = (yT(d + h) - yT(d - h))/(2*h)
    G = jac(lambda y: np.r_[casimirs(y), S.rod.H(y), y[2]], p)
    Q, _ = np.linalg.qr(G.T)
    P = np.eye(9) - Q@Q.T
    cols = [S.rod.rhs(0, p), Xm3(p), td, reflect(a)@td]
    M = np.column_stack([P@v/np.linalg.norm(P@v) for v in cols])
    return np.linalg.svd(M, compute_uv=False)


def thesis_two_condition(S, d, T, a):
    """Emulates the legacy Fortran shooting: solve only m.u_a = n.u_a = 0 at a
    fixed reversor angle, then report the omitted third condition B.u_a."""
    s = root(lambda z: S.residual([z[0], z[1], a])[:2], [d, T], method="hybr",
             options=dict(xtol=1e-13))
    return s.x, S.residual([s.x[0], s.x[1], a])


def straight_rod_miss(S, z0):
    """Least-squares minimum of |G| for the straight rod (no exact zero for eps > 0)."""
    L = least_squares(S.residual, z0, xtol=1e-15, ftol=1e-15, gtol=1e-15)
    return L.x, np.linalg.norm(L.fun)


def pulses(S, z, n=8000, order=40):
    """Distance of the orbit from the helix's twist orbit over [0, 2T]."""
    sol = S.rod.flow(S.start(z[0]), 2*z[1], dense_output=True)
    ts = np.linspace(0, 2*z[1], n)
    return ts, np.array([orbit_distance(sol.sol(t), S.yh) for t in ts])


def count_pulses(S, z, prominence=0.5, n=8000):
    """Number of excursions (peaks of the distance from the helix orbit) over [0, 2T]."""
    from scipy.signal import find_peaks
    t, D = pulses(S, z, n)
    return len(find_peaks(D, prominence=prominence)[0])


def return_distance(S, z):
    """Distance from y(2T) to the helix's twist orbit, by forward integration over [0, 2T].
    Diagnostic only: for long orbits it is dominated by integration error (growth ~ exp(2 kappa T))."""
    return orbit_distance(S.rod.flow(S.start(z[0]), 2*z[1]).y[:, -1], S.yh)


def mirror_distance(S, z):
    """Return distance from reversibility: if G(T) = 0 then y(T + s) = R_a y(T - s), so
    y(2T) = R_a y(0) exactly.  Distance of R_a y(0) from the helix's twist orbit; needs no integration."""
    return orbit_distance(reflect(z[2]) @ S.start(z[0]), S.yh)


def accepted(o, tol_res=1e-9, tol_mirror=1e-5):
    """Acceptance of a solved orbit record (dict with res, sigma_min, mirror): the three
    reversibility conditions hold (|G(T)| < tol_res), the orbit is transversal (sigma_min > 0)
    and R_a y(0) lies on the helix's orbit to tol_mirror."""
    return o["res"] < tol_res and o["sigma_min"] > 0 and o["mirror"] <= tol_mirror
