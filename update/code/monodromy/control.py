"""Control: a loop of the same size whose image does NOT encircle the critical value.
z_u = 1 + 0.3 e^{i phi} never winds around 0."""
import numpy as np
import loop as L
from lattice import lattice_vectors
from basis import basis_from
from flows import refine
eps, N = 1e-2, 48
def pt(phi):
    vu, vs = L.vu/np.linalg.norm(L.vu), L.vs/np.linalg.norm(L.vs)
    return L.to_leaf(L.yh + eps*(((1+0.3*np.exp(1j*phi))*vu).real + vs.real))
x0 = pt(0.0)
out, err, D = basis_from(x0, lattice_vectors(x0))
b = [o[0] for o in out]; B0 = [v.copy() for v in b]
for k in range(1, N+1):
    b = [refine(pt(2*np.pi*k/N), v)[0] for v in b]
M = np.array([B0[0][:2], B0[1][:2]]).T
print("control loop: final basis in initial basis:")
for v in b:
    a1, a2 = np.linalg.solve(M, v[:2]); print("  ", np.round([a1, a2], 6))
