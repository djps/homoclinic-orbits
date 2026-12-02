#!/usr/bin/env python3
"""
Reversible homoclinic orbits to a small helix at the thesis parameters (todo task 1; thesis
Fig. 6.7 / Table 6.6).

Rod (m3, n3, B3) = (1.7, 1, 0.34), i.e. m = 1.7, lambda = 1/5, nu = 1/3, with the thesis
perturbation Rod.thesis(eps): isotropic compliance 1/J = 1/K_a = eps (the Fortran
`shooting/` model with gamma = sigma = 0).

For each helix amplitude w1 and each eps: 36 departure phases, Tmax = 150, Shooter.guesses,
then solve each candidate, de-duplicate, and record T, the number of pulses, sigma_min
(transversality), the return distance from reversibility (R.mirror_distance) and, as a diagnostic,
the forward-integrated return distance after 2T. Acceptance: R.accepted (|G(T)| < 1e-9, sigma_min > 0,
mirror <= 1e-5).

Usage: python3 helix_thesis.py [--sigma-max 0.03] [--workers N]
Output: ../data/helix_thesis.json
"""
import argparse, json, os, time
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import reversible_shooting as R

ROD = (1.7, 1.0, 0.34)
W1 = [0.1, 0.05]
EPS = [1e-2, 1e-3, 1e-4]
NPHASE, TMAX = 36, 150.0
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "data", "helix_thesis.json")


def shooter(eps, w1):
    rod = R.Rod.thesis(eps)
    yh, c = R.relative_equilibrium(rod, R.small_helix(*ROD, w1))
    return R.Shooter(rod, yh, c)


def scan(case):
    eps, w1 = case
    S = shooter(eps, w1)
    g = S.guesses(np.linspace(0, 2*np.pi, NPHASE + 1)[:-1], TMAX)
    return case, [list(x) for x in g]


def solve(task):
    eps, w1, z0 = task
    S = shooter(eps, w1)
    try:
        z, res, sv = S.solve(z0)
    except Exception:
        return None
    if not (res < 1e-9 and 1.0 < z[1] < 1.5*TMAX):
        return None
    z[0] = z[0] % (2*np.pi)
    z[2] = (z[2] + np.pi/2) % np.pi - np.pi/2          # reversor angle is defined mod pi
    return dict(eps=eps, w1=w1, delta=z[0], T=z[1], a=z[2], res=res, jac_svmin=sv[-1],
                sigma_min=R.transversality(S, z)[-1],
                ret=R.return_distance(S, z), mirror=R.mirror_distance(S, z),
                pulses=R.count_pulses(S, z, prominence=0.5))


def same(o, p):
    dd = abs(np.angle(np.exp(1j*(o["delta"] - p["delta"]))))
    return dd < 1e-4 and abs(o["T"] - p["T"]) < 1e-4


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sigma-max", type=float, default=0.03)
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    args = ap.parse_args()
    cases = [(e, w) for w in W1 for e in EPS]
    t0 = time.time()
    with ProcessPoolExecutor(args.workers) as ex:
        guesses = dict(ex.map(scan, cases))
        tasks = [(e, w, g[1:]) for (e, w) in cases for g in guesses[(e, w)] if g[0] < args.sigma_max]
        print("%d candidates, scan %.0fs" % (len(tasks), time.time() - t0), flush=True)
        found = [o for o in ex.map(solve, tasks) if o is not None]
    orbits = []
    for o in sorted(found, key=lambda o: (o["w1"], o["eps"], o["T"])):
        if not any(same(o, p) for p in orbits if p["eps"] == o["eps"] and p["w1"] == o["w1"]):
            orbits.append(o)
    out = dict(rod=ROD, nu=1/3, perturbation="isotropic 1/J = 1/K_a = eps (Rod.thesis)",
               d0=1e-6, nphase=NPHASE, Tmax=TMAX, sigma_max=args.sigma_max,
               lam={"%g,%g" % c: complex(shooter(*c).lam).__repr__() for c in cases},
               orbits=orbits)
    json.dump(out, open(OUT, "w"), indent=1)
    print("%d distinct orbits, %.0fs total -> %s" % (len(orbits), time.time() - t0, OUT))
    for o in orbits:
        print("w1=%-5g eps=%-6g pulses=%d  T=%8.4f  delta=%.5f a=%+.5f  sigma_min=%.2e  mirror=%.1e  ret=%.1e  res=%.0e  %s"
              % (o["w1"], o["eps"], o["pulses"], o["T"], o["delta"], o["a"], o["sigma_min"], o["mirror"], o["ret"],
                 o["res"], "ok" if R.accepted(o) else "REJECTED"))


if __name__ == "__main__":
    main()
