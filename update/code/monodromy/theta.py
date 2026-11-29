"""Genus-two theta-function inversion of the Abel-Jacobi flow of the isotropic
magnetic rod.

Curve C: y^2 = P(mu) = mu^4 Gamma(mu).Gamma(mu) (degree 6, real coefficients).
Separated variables: mu_1, mu_2 = zeros of mu^2 Gamma_-(mu) = m_- mu^2 + n_- mu + B_-,
points P_j = (mu_j, y_j) with y_j = mu_j^2 Gamma_3(mu_j).
Dubrovin: sum dmu_j/y_j = 0, sum mu_j dmu_j/y_j = (i/K) ds.
"""
import itertools
import numpy as np
from scipy.integrate import solve_ivp, quad

K, K3 = 1.0, 0.75
E3 = np.array([0, 0, 1.0])
AL = 1/K3 - 1/K


def rhs(s, y):
    m, n, B = y[:3], y[3:6], y[6:]
    u = m/K + AL*m[2]*E3
    return np.concatenate([np.cross(m, u) + np.cross(n, E3),
                           np.cross(n, u) + np.cross(B, E3), np.cross(B, u)])


def Pcoef(y):
    m, n, B = y[:3], y[3:6], y[6:]
    return np.array([K**2, 2*K*m[2], m@m + 2*K*n[2], 2*(n@m + K*B[2]),
                     n@n + 2*m@B, 2*B@n, B@B])


def sep_points(y):
    m, n, B = y[:3], y[3:6], y[6:]
    mm, nm, Bm = m[0]-1j*m[1], n[0]-1j*n[1], B[0]-1j*B[1]
    mus = np.roots([mm, nm, Bm])
    G3 = lambda mu: K*mu + m[2] + n[2]/mu + B[2]/mu**2
    return [(mu, mu**2*G3(mu)) for mu in mus]


# ----------------------------------------------------------------------
# integrals of omega = (1, mu) dmu / y along a straight segment
# ----------------------------------------------------------------------
class Curve:
    def __init__(self, coef):
        self.c = np.asarray(coef, complex)
        self.e = np.roots(self.c)
        self.lead = self.c[0]

    def y2(self, mu):
        return np.polyval(self.c, mu)

    def seg_integral(self, a, b, y_end=None, n=400):
        """int_a^b (1, mu) dmu / y along the segment, y continued along it.
        If a is a branch point the substitution mu = a + (b-a) t^2 removes the
        singularity. If y_end is given, the branch is chosen so that y(b) = y_end."""
        a, b = complex(a), complex(b)
        # Gauss-Legendre in t on [0,1], mu = a + (b-a) t^2  (handles sqrt at a)
        t, wgt = np.polynomial.legendre.leggauss(n)
        t = 0.5*(t + 1); wgt = 0.5*wgt
        mu = a + (b - a)*t**2
        dmu = 2*(b - a)*t
        ys = np.sqrt(self.y2(mu))
        for k in range(1, n):                       # continuity
            if abs(ys[k] - ys[k-1]) > abs(ys[k] + ys[k-1]):
                ys[k] = -ys[k]
        # branch at the end
        yb = np.sqrt(self.y2(b))
        if abs(ys[-1] - yb) > abs(ys[-1] + yb): yb = -yb   # continued value
        sign = 1.0
        if y_end is not None and abs(yb - y_end) > abs(yb + y_end):
            sign = -1.0
        I1 = np.sum(wgt*dmu/ys); I2 = np.sum(wgt*mu*dmu/ys)
        return sign*np.array([I1, I2])

    def pair_period(self, i, j, n=600):
        """Cycle around the segment [e_i, e_j]: 2 int_{e_i}^{e_j}, with the
        substitution mu = mid + h sin(phi) to handle both endpoints."""
        a, b = self.e[i], self.e[j]
        mid, h = 0.5*(a + b), 0.5*(b - a)
        x, w = np.polynomial.legendre.leggauss(n)
        phi = 0.5*np.pi*x; w = 0.5*np.pi*w
        mu = mid + h*np.sin(phi); dmu = h*np.cos(phi)
        ys = np.sqrt(self.y2(mu))
        k0 = n//2
        for k in range(k0+1, n):
            if abs(ys[k] - ys[k-1]) > abs(ys[k] + ys[k-1]): ys[k] = -ys[k]
        for k in range(k0-1, -1, -1):
            if abs(ys[k] - ys[k+1]) > abs(ys[k] + ys[k+1]): ys[k] = -ys[k]
        return 2*np.array([np.sum(w*dmu/ys), np.sum(w*mu*dmu/ys)])


def riemann_matrix(cv):
    """Search a symplectic basis among sums of pair periods so that
    tau = A^{-1} B is symmetric with positive-definite imaginary part."""
    e = cv.e
    # order branch points along a path: sort by real part
    order = np.argsort(e.real + 1e-3*e.imag)
    cv.e = e[order]
    L = {(i, i+1): cv.pair_period(i, i+1) for i in range(5)}
    best = None
    for sg in itertools.product([1, -1], repeat=5):
        Lp = {k: sg[k[0]]*v for k, v in L.items()}
        a1, a2 = Lp[(0, 1)], Lp[(2, 3)]
        for sb in itertools.product([1, -1], repeat=2):
            b1 = Lp[(1, 2)] + sb[0]*Lp[(3, 4)]
            b2 = Lp[(3, 4)]
            A = np.column_stack([a1, a2]); B = np.column_stack([b1, b2])
            for perm in [(b1, b2), (b2, b1)]:
                Bm = np.column_stack(perm)
                tau = np.linalg.solve(A, Bm)
                sym = abs(tau[0, 1] - tau[1, 0])
                pd = np.all(np.linalg.eigvalsh(0.5*(tau.imag + tau.imag.T)) > 0)
                if pd and (best is None or sym < best[0]):
                    best = (sym, A, Bm, tau)
    return best


def theta(z, tau, N=6, char=None):
    """theta[a;b](z|tau), half-integer characteristic char=(a,b) in {0,1/2}^2."""
    a = np.zeros(2) if char is None else np.asarray(char[0])
    b = np.zeros(2) if char is None else np.asarray(char[1])
    s = 0j
    for n1 in range(-N, N+1):
        for n2 in range(-N, N+1):
            n = np.array([n1, n2]) + a
            s += np.exp(1j*np.pi*n@tau@n + 2j*np.pi*n@(z + b))
    return s
