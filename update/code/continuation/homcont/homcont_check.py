#!/usr/bin/env python3
"""HomCont check of the straight rod's N-pulse curves eps(lambda) (todo task 6, check of task 2).

For each requested curve of ../../data/rod_curves.json:
  1. seed: the Python reversible orbit (reversible_shooting.Shooter) nearest to the requested eps is
     re-solved, rotated so that its reversor is R_0, and the whole orbit (half orbit plus its mirror
     image) is written to rod.dat (time scaled to [0, 1], coordinates relative to the rod);
  2. AUTO/HomCont (rod.exe, c.rod.1) continues it both ways in (lambda, eps), with the unfolding
     parameter mu (must stay ~ 0);
  3. comparison: at 8 AUTO points the Python three-condition shooting is solved at the same eps for
     lambda, and the differences are printed.
Results: homcont_results.json.

Usage: python3 homcont_check.py 0:0.02 1:0.06      (curve index : eps of the seed)
Needs rod.exe (make rod.exe) and AUTO_DIR (default ~/auto-07p).
"""
import json, os, subprocess, sys
import numpy as np
from scipy.optimize import root

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.environ.get("HOMCONT_CODE", os.path.join(HERE, "..", ".."))   # update/code (set when run from a copy)
sys.path.insert(0, os.path.join(CODE, "reversible_shooting"))
import reversible_shooting as R

CURVES = json.load(open(os.path.join(CODE, "data", "rod_curves.json")))
AUTO_DIR = os.environ.get("AUTO_DIR", os.path.expanduser("~/auto-07p"))


def residual(eps, T, a, lam):
    S = R.Shooter(R.Rod(eps), np.array([0, 0, 1, 0, 0, 1, 0, 0, lam]), 0.0, phase_ref=3)
    return S, S.residual([0.0, T, a])


def seed(ci, eps_target, n=2000):
    X = np.array(CURVES[ci]["x"])                   # (T, a, eps, lambda), T = half orbit
    T, a, eps, lam = X[np.argmin(abs(np.log(X[:, 2]/eps_target)))]
    s = root(lambda z: residual(eps, *z)[1], [T, a, lam], method="hybr", options=dict(xtol=1e-13))
    T, a, lam = s.x
    S, r = residual(eps, T, a, lam)
    y0 = S.yh
    Y = S.rod.flow(R.twist(S.start(0.0), -a), T, dense_output=True).sol(np.linspace(0, T, n + 1)).T
    full = np.vstack([Y, (R.reflect(0.0) @ Y[::-1][1:].T).T])
    np.savetxt(os.path.join(HERE, "rod.dat"), np.column_stack([np.linspace(0, 1, len(full)), full - y0]), fmt="%.15e")
    open(os.path.join(HERE, "seed.par"), "w").write("%.15e %.15e %.15e\n" % (eps, lam, 2*T))
    return dict(eps=eps, lam=lam, T_half=T, res=float(abs(r).max()))


def run_auto():
    script = ('r1 = run("rod", c="rod.1", UZSTOP={1: [0.001, 0.2]})\n'
              'r2 = run("rod", c="rod.1", DS="-", UZSTOP={1: [0.001, 0.2]})\n'
              'save(r1 + r2, "rod")\n')
    open(os.path.join(HERE, "run_rod.auto"), "w").write(script)
    subprocess.run([os.path.join(AUTO_DIR, "bin", "auto"), "run_rod.auto"], cwd=HERE, check=True,
                   stdout=subprocess.DEVNULL, env=dict(os.environ, AUTO_DIR=AUTO_DIR))
    A = []
    for line in open(os.path.join(HERE, "b.rod")):
        w = line.split()
        if len(w) > 11 and w[0] == "1" and w[1].lstrip("-").isdigit():
            A.append((float(w[4]), float(w[10]), float(w[11])))     # lambda, eps, mu
    return np.array(A)


def compare(ci, A, nsel=8):
    X = np.array(CURVES[ci]["x"])
    out = []
    for lamA, eps, mu in A[np.linspace(0, len(A) - 1, nsel).astype(int)]:
        j = np.argmin(abs(np.log(X[:, 2]/eps)) + 50*abs(X[:, 3] - lamA))
        s = root(lambda z: residual(eps, *z)[1], [X[j, 0], X[j, 1], lamA], method="hybr", options=dict(xtol=1e-13))
        res = float(abs(residual(eps, *s.x)[1]).max())
        out.append(dict(eps=eps, lambda_auto=lamA, lambda_python=s.x[2], diff=lamA - s.x[2], res=res, mu=mu))
        print("   eps %.6f  lambda HomCont %.8f  shooting %.8f  diff %+.1e  (shooting res %.0e)"
              % (eps, lamA, s.x[2], lamA - s.x[2], res), flush=True)
    return out


def main():
    results = []
    for arg in sys.argv[1:] or ["0:0.02", "1:0.06"]:
        ci, e = arg.split(":")
        ci = int(ci)
        sd = seed(ci, float(e))
        A = run_auto()
        print("curve %d (%d-pulse): seed eps %.5f lambda %.6f; HomCont %d points, eps %.4g..%.4g, max |mu| %.1e"
              % (ci, CURVES[ci]["pulses"], sd["eps"], sd["lam"], len(A), A[:, 1].min(), A[:, 1].max(),
                 abs(A[:, 2]).max()), flush=True)
        cmp = compare(ci, A)
        results.append(dict(curve=ci, pulses=CURVES[ci]["pulses"], seed=sd, n_points=len(A),
                            eps_range=[A[:, 1].min(), A[:, 1].max()], max_mu=float(abs(A[:, 2]).max()),
                            max_abs_diff=max(abs(c["diff"]) for c in cmp), comparison=cmp,
                            branch=A.tolist()))
    json.dump(results, open(os.path.join(HERE, "homcont_results.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
