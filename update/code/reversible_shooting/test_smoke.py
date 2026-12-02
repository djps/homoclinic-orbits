"""Smoke tests for reversible_shooting.py (todo task 0): a few seconds in total."""
import numpy as np
import reversible_shooting as R

ROD = (1.0, 1.0, 0.3)


def test_straight_rod_eigenvalue():
    """The straight rod (1, 1, 0.3) of Rod(0) has the decay rate kappa = 0.8182."""
    y = np.array([0, 0, ROD[0], 0, 0, ROD[1], 0, 0, ROD[2]])
    ev = np.linalg.eigvals(R.jac(lambda z: R.Rod(0.0).rhs(0, z), y))
    assert abs(max(ev.real) - 0.8182) < 1e-3


def test_relative_equilibrium_converges():
    rod = R.Rod(0.05)
    yh, c = R.relative_equilibrium(rod, R.small_helix(*ROD, 0.1))
    assert np.all(np.isfinite(yh)) and np.isfinite(c)
    assert R.orbit_distance(yh, np.array([0, 0, ROD[0], 0, 0, ROD[1], 0, 0, ROD[2]])) > 1e-3


def test_primary_helix_orbit_solves():
    """The primary helix homoclinic orbit at eps = 0.05 (default eigenvector phase)."""
    rod = R.Rod(0.05)
    yh, c = R.relative_equilibrium(rod, R.small_helix(*ROD, 0.1))
    S = R.Shooter(rod, yh, c)
    z, res, sv = S.solve([0.57958, 19.9660, 1.6194])
    assert res < 1e-9
    assert abs(z[1] - 19.966) < 1e-2
    assert R.mirror_distance(S, z) < 1e-5
