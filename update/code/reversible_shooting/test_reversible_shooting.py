"""pytest: the thesis perturbation Rod.thesis(eps) reproduces the Fortran right-hand side."""
import numpy as np
import reversible_shooting as R

NU, M, LAM = 1/3, 1.7, 0.2


def fortran_rhs(Y, eps):
    """Base flow of USRFUN_N in shooting/newton.f (components 1-10, xT = 1, rho = gamma = sigma = 0)."""
    x1, x2, x3, x4, x5, x6, q1, q2, q3, q4 = Y
    d1, d2, d3 = 2*(q1*q4 + q2*q3), -2*(q1*q3 - q2*q4), q3**2 + q4**2 - q1**2 - q2**2
    le = LAM*eps
    return np.array([
        (1 + NU)*x2*x6 - x3*x5 + LAM*d1 + le*x3*d1 - le*x2*d3,
        x3*x4 - (1 + NU)*x1*x6 + LAM*d2 + le*x1*d3 + le*x3*d2,
        x1*x5 - x2*x4 - le*x2*d2 - le*x1*d1,
        NU*x5*x6 + x2/M**2,
        -NU*x4*x6 - x1/M**2,
        0.0,
        0.5*(x4*q4 - x5*q3 + x6*(NU + 1)*q2),
        0.5*(x4*q3 + x5*q4 - x6*(NU + 1)*q1),
        0.5*(-x4*q2 + x5*q1 + x6*(NU + 1)*q4),
        0.5*(-x4*q1 - x5*q2 - x6*(NU + 1)*q3)])


def to_body(Y):
    """Fortran state -> (m, n, B) of reversible_shooting, with K = 1, K3 = 3/4."""
    q1, q2, q3, q4 = Y[6:]
    d1, d2, d3 = 2*(q1*q4 + q2*q3), -2*(q1*q3 - q2*q4), q3**2 + q4**2 - q1**2 - q2**2
    return np.r_[M*Y[3:6], Y[0:3], M*LAM*np.array([-d2, d1, d3])]


def mismatch(rod, eps, n=20, seed=0):
    rng, h, err = np.random.default_rng(seed), 1e-7, 0.0
    for _ in range(n):
        Y = rng.normal(size=10)
        Y[6:] /= np.linalg.norm(Y[6:])
        F = fortran_rhs(Y, eps)
        dy = (to_body(Y + h*F) - to_body(Y - h*F))/(2*h)*M      # s = s_F / M
        err = max(err, np.max(abs(dy - rod.rhs(0, to_body(Y)))))
    return err


def test_thesis_perturbation_matches_fortran():
    for eps in (0.0, 0.01, 0.1):
        assert mismatch(R.Rod.thesis(eps), eps) < 1e-6


def test_axial_only_does_not_match_fortran():
    assert mismatch(R.Rod(iJ=0, iKa=0.1), 0.1) > 1e-2
