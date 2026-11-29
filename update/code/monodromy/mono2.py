"""Monodromy with the initial basis obtained by continuation from the verified
eps=1e-2 basis (no re-detection). mode = 'link' (loop around the critical value)
or 'control' (z_u = 1 + 0.3 e^{i phi}, does not encircle it)."""
import numpy as np, sys
import loop as L
from flows import refine
TW = 2*np.pi
mode, eps, N = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
vu, vs = L.vu/np.linalg.norm(L.vu), L.vs/np.linalg.norm(L.vs)
def pt(phi, e, a=0.0):
    if mode == 'link':
        return L.to_leaf(L.yh + e*(vu.real + (np.exp(1j*phi)*vs).real))
    return L.to_leaf(L.yh + e*(((1 + a*np.exp(1j*phi))*vu).real + vs.real))
b = list(np.load('hist_eps0.01.npy')[0])          # basis at eps=1e-2, phi=0 (link loop)
# continue in eps from 1e-2 to eps (phi = 0, a = 0: both modes start at the same point)
for e in np.geomspace(1e-2, eps, 12)[1:] if eps != 1e-2 else []:
    b = [refine(pt(0.0, e), v)[0] for v in b]
amp = 0.3 if mode == 'control' else 0.0
if mode == 'control':                               # switch on the control loop radius
    for a in np.linspace(0, amp, 7)[1:]:
        b = [refine(pt(0.0, eps, a), v)[0] for v in b]
B0 = [v.copy() for v in b]
print(mode, 'eps', eps, 'initial basis', [np.round(v, 5) for v in b], flush=True)
for k in range(1, N+1):
    x = pt(2*np.pi*k/N, eps, amp)
    nb = []
    for v in b:
        w, res = refine(x, v)
        if res > 1e-8: raise SystemExit('failed at k=%d res=%.1e' % (k, res))
        nb.append(w)
    b = nb
M = np.array([B0[0][:2], B0[1][:2]]).T
print('final basis in terms of initial (b1, b2, twist):')
for v in b:
    a1, a2 = np.linalg.solve(M, v[:2])
    kk = (v[2] - round(a1)*B0[0][2] - round(a2)*B0[1][2])/TW
    print('  ', np.round([a1, a2, kk], 6), flush=True)
