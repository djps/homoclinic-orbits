"""Continue the period lattice around a loop linking the focus-focus helix curve."""
import numpy as np, sys
from loop import *
from lattice import lattice_vectors
from basis import basis_from
TW = 2*np.pi
eps = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-2
N = int(sys.argv[2]) if len(sys.argv) > 2 else 48
x0 = loop_point(0.0, eps)
vec = lattice_vectors(x0)
out, err, D = basis_from(x0, vec)
b = [o[0] for o in out]
print("eps=%g  initial basis (T, s, th):" % eps)
for v, r in out: print("  ", np.round(v, 6), "res %.1e" % r)
B0 = [v.copy() for v in b]
hist = [np.array(b)]
for k in range(1, N+1):
    phi = 2*np.pi*k/N
    x = loop_point(phi, eps)
    nb = []
    for v in b:
        w, res = refine(x, v)
        if res > 1e-8:
            raise SystemExit("continuation failed at k=%d (res %.1e)" % (k, res))
        nb.append(w)
    b = nb
    hist.append(np.array(b))
    print("k=%2d phi=%.3f  b1=%s  b2=%s" % (k, phi, np.round(b[0], 4), np.round(b[1], 4)), flush=True)
np.save("hist_eps%g.npy" % eps, np.array(hist))
# express final basis in the initial one (plus the twist vector (0,0,2pi))
M = np.array([B0[0][:2], B0[1][:2]]).T
print("\nfinal vectors in terms of the initial basis (b1, b2, twist):")
for v in b:
    a1, a2 = np.linalg.solve(M, v[:2])
    k = (v[2] - round(a1)*B0[0][2] - round(a2)*B0[1][2])/TW
    print("  ", np.round([a1, a2, k], 6))
