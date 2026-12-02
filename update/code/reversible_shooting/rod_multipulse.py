"""
Computation 2: reversible N-pulse homoclinic orbits of the straight rod as a
codimension-one problem.  delta is a symmetry direction (fixed at 0); for each eps solve
the first two reversibility conditions for (T, a) and track the third, g = B.u_a, along
branches in eps.  Zeros of g are N-pulse homoclinic orbits of the rod; refine them by
solving all three conditions for (T, a, eps).

Rod (m3, n3, B3) = (1, 1, lambda), i.e. m = 1; default perturbation Rod(eps) (1/K_a = eps, 1/J = 2 eps).

Usage: python3 rod_multipulse.py eps0 Tmax [--lam 0.3] [--eps-min 1e-4] [--neps-per-decade 30]
Output: ../data/comp2_lam<lam>_eps<eps0>.json   (list of branches: n, br = [(eps, T, a, g)], zeros)
"""
import argparse, json, os
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import reversible_shooting as R
from scipy.optimize import root
from scipy.signal import find_peaks

HERE = os.path.dirname(os.path.abspath(__file__))
LAM = 0.3


def rod0(lam):
    return np.array([0, 0, 1, 0, 0, 1, 0, 0, lam])


def S_(e, lam):
    return R.Shooter(R.Rod(e), rod0(lam), 0.0, phase_ref=3)


def two(e, T, a, lam):
    S = S_(e, lam)
    s = root(lambda z: S.residual([0.0, z[0], z[1]])[:2], [T, a], method="hybr", options=dict(xtol=1e-12))
    G = S.residual([0.0, *s.x])
    return s.x, G, max(abs(G[:2]))


def npulse(e, T2, lam):
    """Number of large excursions (peaks of |y - rod| with prominence > 0.5) over [0, 2T]."""
    S = S_(e, lam)
    sol = S.rod.flow(S.start(0.0), T2, dense_output=True)
    ts = np.linspace(0, T2, 6000)
    D = np.linalg.norm(sol.sol(ts).T - rod0(lam), axis=1)
    return len(find_peaks(D, prominence=0.5)[0]), D.min()


def refine_zero(b1, b2, lam):
    """Solve all three conditions for (T, a, eps) from a sign change of g between b1 and b2."""
    e1, T1, a1, g1 = b1
    e2, T2, a2, g2 = b2
    t = g1/(g1 - g2)
    z0 = [T1 + t*(T2 - T1), a1 + t*(a2 - a1), e1 + t*(e2 - e1)]
    s = root(lambda z: S_(z[2], lam).residual([0.0, z[0], z[1]]), z0, method="hybr", options=dict(xtol=1e-12))
    res = max(abs(S_(s.x[2], lam).residual([0.0, *s.x[:2]])))
    n2, dmin = npulse(s.x[2], 2*s.x[0], lam)
    return [*s.x, res, n2]


def track(args):
    """Follow one branch of two-condition solutions from eps0 down the eps grid."""
    T, a, EPS, lam, Tcap = args
    (T, a), G, r = two(EPS[0], T, a, lam)
    if r > 1e-9:
        return None
    n, _ = npulse(EPS[0], 2*T, lam)
    br = [(EPS[0], T, a, G[2])]
    e = EPS[0]
    for target in EPS[1:]:
        # step towards target, bisecting (in log eps) up to 6 times when the branch jumps
        depth = 0
        while e > target*(1 + 1e-12):
            en = max(target, e*(target/e)**(0.5**depth))
            (T2, a2), G, r = two(en, T, a, lam)
            if r > 1e-9 or abs(T2 - T) > 1.5:
                depth += 1
                if depth > 6:
                    break
                continue
            e, T, a = en, T2, a2
            br.append((e, T, a, G[2]))
            depth = max(depth - 1, 0)
        if e > target*(1 + 1e-12) or T > Tcap:
            break
    g = np.array([b[3] for b in br])
    zeros = []
    for i in np.where(np.diff(np.sign(g)) != 0)[0]:
        z = refine_zero(br[i], br[i+1], lam)
        if z[3] < 1e-9 and min(br[i][0], br[i+1][0]) <= z[2] <= max(br[i][0], br[i+1][0]):
            zeros.append(z)
    return dict(n=n, br=br, zeros=zeros)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("eps0", type=float)
    ap.add_argument("Tmax", type=float)
    ap.add_argument("--lam", type=float, default=LAM)
    ap.add_argument("--eps-min", type=float, default=1e-4)
    ap.add_argument("--neps-per-decade", type=int, default=30)
    ap.add_argument("--workers", type=int, default=os.cpu_count())
    args = ap.parse_args()
    e0, Tmax, lam = args.eps0, args.Tmax, args.lam
    S = S_(e0, lam)
    sol = S.rod.flow(S.start(0.0), Tmax, dense_output=True)
    ts = np.linspace(0, Tmax, 12000)
    Y = sol.sol(ts).T
    far = np.linalg.norm(Y - rod0(lam), axis=1) > 0.3
    sg = np.array([S.sigma(y) for y in Y])
    cands = [(ts[i], S.best_angle(Y[i])) for i in range(1, len(ts) - 1)
             if far[i] and sg[i] < sg[i-1] and sg[i] <= sg[i+1] and sg[i] < 0.3]
    print("lambda", lam, "eps0", e0, "candidates", len(cands), flush=True)
    neps = int(round(np.log10(e0/args.eps_min)*args.neps_per_decade)) + 1
    EPS = np.geomspace(e0, args.eps_min, neps)
    with ProcessPoolExecutor(args.workers) as ex:
        branches = [b for b in ex.map(track, [(T, a, EPS, lam, 2*Tmax) for T, a in cands]) if b is not None]
    for b in branches:
        g = np.array([x[3] for x in b["br"]])
        print("branch: %d-pulse, T(eps0)=%.3f, tracked to eps=%.2e (T=%.2f), g from %.2e to %.2e, sign changes %d"
              % (b["n"], b["br"][0][1], b["br"][-1][0], b["br"][-1][1], g[0], g[-1],
                 np.sum(np.diff(np.sign(g)) != 0)), flush=True)
        for z in b["zeros"]:
            print("   ZERO: eps=%.6g T=%.4f a=%.4f res=%.1e  %d-pulse homoclinic orbit of the straight rod"
                  % (z[2], z[0], z[1], z[3], z[4]),
                  flush=True)
    out = os.path.join(HERE, "..", "data", "comp2_lam%g_eps%g.json" % (lam, e0))
    json.dump(branches, open(out, "w"))
    print("->", out)


if __name__ == "__main__":
    main()
