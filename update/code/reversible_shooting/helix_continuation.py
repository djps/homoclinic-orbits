#!/usr/bin/env python3
"""
Continuation of the helix homoclinic families (todo task 3), with the pseudo-arclength driver
continuation.py.  Unknowns x = (delta, T, a, p); delta uses the normalised eigenvector phase
(phase_ref = 3) so that it is continuous along a family.

amplitude [eps ...]
    The 1-, 3-, 5- and 7-pulse orbits of make_helix_homoclinic.py (rod (1, 1, 0.3), eps = 0.05,
    helix amplitude w1 = 0.1, default perturbation Rod(eps)) continued in w1 (p = w1) through the
    fold where each orbit meets its partner, and back up to w1 = 0.1 on the partner branch.
    Fold amplitude a* = distance of the helix from the rod at the fold.
    Output: ../data/helix_fold_eps<eps>.json

homotopy
    The primary pair (A, B) at eps = 0.05, w1 = 0.1, continued along the path
    p = t in [0, 1]:  (m, lambda) = (1 + 0.7 t, 0.3 - 0.1 t),  (m3, n3, B3) = (m, 1, lambda m),
    from (1, 0.3) to the thesis parameters (1.7, 1/5).  At t = 1 the perturbation is then
    deformed from Rod(eps) (1/J = 2 eps) to Rod.thesis(eps) (1/J = eps), p = s in [0, 1], and finally
    eps is lowered from 0.05 to 0.01, p = log(eps), for comparison with helix_thesis.py.
    Output: ../data/helix_homotopy.json
"""
import json, os, sys
from functools import lru_cache
import numpy as np
import reversible_shooting as R
import continuation as C

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")
ROD0 = (1.0, 1.0, 0.3)
# orbits at eps = 0.05, w1 = 0.1, default eigenvector phase (make_helix_homoclinic.py, helix_amplitude.py)
STARTS = {"1-pulse A": [0.57958, 19.9660, 1.6194], "1-pulse B": [3.42959, 19.9721, 1.9013],
          "3-pulse": [2.54681, 28.4467, 0.0445], "5-pulse": [1.86933, 36.3705, 1.6761],
          "7-pulse": [1.31604, 44.8861, 2.5906]}


@lru_cache(maxsize=256)
def shooter(eps, rod=ROD0, w1=0.1, iJ_factor=2.0, ref=3):
    r = R.Rod(iJ=iJ_factor*eps, iKa=eps)
    yh, c = R.relative_equilibrium(r, R.small_helix(*rod, w1))
    return R.Shooter(r, yh, c, phase_ref=ref)


def to_ref(z, eps=0.05, rod=ROD0, w1=0.1):
    """Convert delta from numpy's eigenvector phase to the normalised phase."""
    z = list(z)
    z[0] += np.angle(shooter(eps, rod, w1, 2.0, None).v[3])
    return z


def amp(eps, w1, rod=ROD0):
    return R.orbit_distance(shooter(eps, rod, w1).yh, np.array([0, 0, rod[0], 0, 0, rod[1], 0, 0, rod[2]]))


def log(p):
    x = p.x
    print("   p=%.6g delta=%.5f T=%.4f a=%.4f res=%.0e det=%+.2e%s" % (x[3], x[0], x[1], x[2], p.res, p.det,
                                                                    "  FOLD" if p.fold else ""), flush=True)


# ------------------------------------------------------------------ amplitude
def amplitude_family(args):
    name, eps = args
    z = to_ref(STARTS[name])
    if eps != 0.05:                                        # natural continuation in eps at w1 = 0.1
        for e in np.geomspace(0.05, eps, 8)[1:]:
            z, r, sv = shooter(e).solve(z)
            if r > 1e-9:
                return dict(name=name, eps=eps, error="eps continuation failed at %g" % e)
    F = lambda x: shooter(eps, ROD0, float(x[3])).residual(x[:3])
    stop = lambda x: ("back at w1 = 0.1" if x[3] > 0.1 else None) if x[3] > 0.0 else "w1 < 0"
    pts, reason, folds = C.follow(F, [*z, 0.1], [0.3, 1.0, 0.3, 0.01], param=3, direction=-1, ds=0.3,
                                  ds_max=2.0, nmax=200, stop=stop, fd=[1e-6, 1e-6, 1e-6, 1e-7], tol=1e-9)
    out = dict(name=name, eps=eps, reason=reason, x=[list(p.x) for p in pts], res=[p.res for p in pts],
               det=[p.det for p in pts], folds=[])
    for f in folds:
        w = f["x"][3]
        out["folds"].append(dict(w1=w, amp=amp(eps, w), x=f["x"]))
    # sigma_min along the branch, on a subsample
    out["sigma"] = [[p.x[3], R.transversality(shooter(eps, ROD0, float(p.x[3])), p.x[:3])[-1]]
                    for p in pts[::max(1, len(pts)//25)]]
    # pulses at the end (the partner orbit at w1 = 0.1)
    xe = pts[-1].x
    out["end_pulses"] = R.count_pulses(shooter(eps, ROD0, float(xe[3])), xe[:3])
    out["end_T"] = xe[1]
    return out


# ------------------------------------------------------------------ homotopy
def path_rod(t):
    m, lam = 1 + 0.7*t, 0.3 - 0.1*t
    return (m, 1.0, lam*m)


def homotopy(name):
    eps, w1 = 0.05, 0.1
    z = to_ref(STARTS[name])
    legs = []
    # leg 1: (m, lambda) path
    F1 = lambda x: shooter(eps, path_rod(float(x[3])), w1).residual(x[:3])
    pts, reason, folds = C.follow(F1, [*z, 0.0], [0.3, 1.0, 0.3, 0.05], param=3, direction=+1, ds=0.3,
                                  ds_max=1.5, nmax=300, stop=lambda x: "t = 1" if x[3] >= 1 else
                                  ("t < 0" if x[3] < -0.05 else None), fd=[1e-6, 1e-6, 1e-6, 1e-7], tol=1e-9)
    legs.append(dict(leg="(m, lambda) from (1, 0.3) to (1.7, 0.2)", reason=reason,
                     x=[list(p.x) for p in pts], res=[p.res for p in pts], folds=[f["x"] for f in folds]))
    if reason != "t = 1":
        return dict(name=name, legs=legs)
    z, r, _ = shooter(eps, path_rod(1.0), w1).solve(pts[-1].x[:3])
    legs[-1]["end"] = dict(z=list(z), res=r)
    rod1 = path_rod(1.0)
    # leg 2: perturbation model, 1/J = (2 - s) eps
    F2 = lambda x: shooter(eps, rod1, w1, 2.0 - float(x[3])).residual(x[:3])
    pts, reason, folds = C.follow(F2, [*z, 0.0], [0.3, 1.0, 0.3, 0.05], param=3, direction=+1, ds=0.5,
                                  ds_max=2.0, nmax=100, stop=lambda x: "s = 1" if x[3] >= 1 else None,
                                  fd=[1e-6, 1e-6, 1e-6, 1e-6], tol=1e-9)
    legs.append(dict(leg="1/J from 2 eps to eps", reason=reason, x=[list(p.x) for p in pts],
                     res=[p.res for p in pts], folds=[f["x"] for f in folds]))
    if reason != "s = 1":
        return dict(name=name, legs=legs)
    z, r, _ = shooter(eps, rod1, w1, 1.0).solve(pts[-1].x[:3])
    # leg 3: eps from 0.05 down to 0.01 in the thesis model, p = log(eps)
    F3 = lambda x: shooter(float(np.exp(x[3])), rod1, w1, 1.0).residual(x[:3])
    pts, reason, folds = C.follow(F3, [*z, np.log(eps)], [0.3, 1.0, 0.3, 0.3], param=3, direction=-1, ds=0.5,
                                  ds_max=2.0, nmax=100, stop=lambda x: "eps = 0.01" if x[3] <= np.log(0.01) else None,
                                  fd=[1e-6, 1e-6, 1e-6, 1e-6], tol=1e-9)
    legs.append(dict(leg="eps from 0.05 to 0.01, thesis model", reason=reason, x=[list(p.x) for p in pts],
                     res=[p.res for p in pts], folds=[f["x"] for f in folds]))
    if reason == "eps = 0.01":
        S = shooter(0.01, rod1, w1, 1.0)
        z, r, _ = S.solve(pts[-1].x[:3])
        if r < 1e-9:
            # same orbit in helix_thesis.py's convention (numpy eigenvector phase, a mod pi)
            S0 = R.Shooter(R.Rod.thesis(0.01), S.yh, S.c)
            d_np = (z[0] + np.angle(S.v[3]/S0.v[3])) % (2*np.pi)
            legs[-1]["end"] = dict(z=list(z), res=r, delta_numpy=d_np, a_mod_pi=(z[2] + np.pi/2) % np.pi - np.pi/2,
                                   sigma_min=R.transversality(S, z)[-1], pulses=R.count_pulses(S, z))
    return dict(name=name, legs=legs)


def main():
    from concurrent.futures import ProcessPoolExecutor
    mode = sys.argv[1] if len(sys.argv) > 1 else "amplitude"
    with ProcessPoolExecutor(os.cpu_count()) as ex:
        if mode == "amplitude":
            EPS = [float(e) for e in sys.argv[2:]] or [0.05]
            tasks = [(n, e) for e in EPS for n in STARTS if n != "1-pulse B"]
            res = list(ex.map(amplitude_family, tasks))
            for e in EPS:
                R_ = [r for r in res if r["eps"] == e]
                json.dump(R_, open(os.path.join(DATA, "helix_fold_eps%g.json" % e), "w"))
            for r in res:
                if "error" in r:
                    print(r["name"], r["eps"], r["error"])
                    continue
                X = np.array(r["x"])
                print("%-10s eps=%g: %d points, %s, max res %.0e, end T=%.3f (%d-pulse at w1=%.3f)"
                      % (r["name"], r["eps"], len(X), r["reason"], max(r["res"]), r["end_T"], r["end_pulses"],
                         X[-1, 3]))
                for f in r["folds"]:
                    print("    fold: w1=%.5f  a*=%.5f  a*/eps=%.3f" % (f["w1"], f["amp"], f["amp"]/r["eps"]))
        else:
            res = list(ex.map(homotopy, ["1-pulse A", "1-pulse B"]))
            json.dump(res, open(os.path.join(DATA, "helix_homotopy.json"), "w"))
            for r in res:
                print(r["name"])
                for L in r["legs"]:
                    X = np.array(L["x"])
                    print("   %-45s %s: %d points, p %.4f -> %.4f, T %.3f -> %.3f, max res %.0e, %d folds"
                          % (L["leg"], L["reason"], len(X), X[0, 3], X[-1, 3], X[0, 1], X[-1, 1], max(L["res"]),
                             len(L["folds"])))
                    if "end" in L:
                        print("      end:", {k: (np.round(v, 5).tolist() if not isinstance(v, int) else v)
                                             for k, v in L["end"].items()})


if __name__ == "__main__":
    main()
