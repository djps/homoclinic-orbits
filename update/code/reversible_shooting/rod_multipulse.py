"""
Computation 2: reversible N-pulse homoclinic orbits of the straight rod as a
codimension-one problem.  delta is a symmetry direction (fixed at 0); for each eps solve
the first two reversibility conditions for (T, a) and track the third, g = B.u_a, along
branches in eps.  Zeros of g are N-pulse homoclinic orbits of the rod; refine them by
solving all three conditions for (T, a, eps).
"""
import numpy as np, sys, json, reversible_shooting as R
from scipy.optimize import root
from scipy.signal import argrelextrema

rod0 = np.array([0, 0, 1, 0, 0, 1, 0, 0, 0.3])
def S_(e): return R.Shooter(R.Rod(e), rod0, 0.0, phase_ref=3)

def two(e, T, a):
    S = S_(e)
    s = root(lambda z: S.residual([0.0, z[0], z[1]])[:2], [T, a], method="hybr", options=dict(xtol=1e-12))
    G = S.residual([0.0, *s.x])
    return s.x, G, max(abs(G[:2]))

from scipy.signal import find_peaks

def npulse(e, T2):
    """Number of large excursions (peaks of |y - rod| with prominence > 0.5) over [0, 2T]."""
    S = S_(e)
    sol = S.rod.flow(S.start(0.0), T2, dense_output=True)
    ts = np.linspace(0, T2, 6000)
    D = np.linalg.norm(sol.sol(ts).T - rod0, axis=1)
    return len(find_peaks(D, prominence=0.5)[0]), D.min()

# usage: python3 rod_multipulse.py eps0 Tmax   (e.g. 0.1 90)
e0 = float(sys.argv[1])
Tmax = float(sys.argv[2])
S = S_(e0)
sol = S.rod.flow(S.start(0.0), Tmax, dense_output=True)
ts = np.linspace(0, Tmax, 12000)
Y = sol.sol(ts).T
far = np.linalg.norm(Y - rod0, axis=1) > 0.3
sg = np.array([S.sigma(y) for y in Y])
cands = [(ts[i], S.best_angle(Y[i])) for i in range(1, len(ts)-1) if far[i] and sg[i] < sg[i-1] and sg[i] <= sg[i+1] and sg[i] < 0.3]
print("eps0", e0, "candidates", len(cands), flush=True)
EPS = np.geomspace(e0, 0.004, 110)
branches = []
for T, a in cands:
    (T, a), G, r = two(e0, T, a)
    if r > 1e-9: continue
    n, _ = npulse(e0, 2*T)
    br = [(e0, T, a, G[2])]
    for e in EPS[1:]:
        (T2, a2), G, r = two(e, T, a)
        if r > 1e-9 or abs(T2 - T) > 1.5: break
        T, a = T2, a2
        br.append((e, T, a, G[2]))
    g = np.array([b[3] for b in br])
    print("branch: %d-pulse, T(eps0)=%.3f, tracked to eps=%.4f, g from %.2e to %.2e, sign changes %d"
          % (n, br[0][1], br[-1][0], g[0], g[-1], np.sum(np.diff(np.sign(g)) != 0)), flush=True)
    zeros = []
    for i in np.where(np.diff(np.sign(g)) != 0)[0]:
        e1, T1, a1, g1 = br[i]
        e2, T2, a2, g2 = br[i+1]
        t = g1/(g1 - g2)
        z0 = [T1 + t*(T2 - T1), a1 + t*(a2 - a1), e1 + t*(e2 - e1)]
        s = root(lambda z: S_(z[2]).residual([0.0, z[0], z[1]]), z0, method="hybr", options=dict(xtol=1e-12))
        res = max(abs(S_(s.x[2]).residual([0.0, *s.x[:2]])))
        n2, dmin = npulse(s.x[2], 2*s.x[0])
        zeros.append([*s.x, res, n2])
        print("   ZERO: eps=%.6f T=%.4f a=%.4f res=%.1e  %d-pulse homoclinic orbit of the straight rod"
              % (s.x[2], s.x[0], s.x[1], res, n2), flush=True)
    branches.append(dict(n=n, br=br, zeros=zeros))
json.dump(branches, open("../data/comp2_eps%g.json" % e0, "w"))
