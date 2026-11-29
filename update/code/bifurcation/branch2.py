import numpy as np
from leaf import *
from helixcurve import G, JG, continue_branch
def newton(z):
    for _ in range(50):
        J = JG(z); dz = np.linalg.lstsq(J, -G(z), rcond=None)[0]; z = z + dz
        if np.linalg.norm(dz) < 1e-13: break
    return z
def exps(z):
    p, r, w1, w3 = z; w = np.array([w1, 0, w3])
    Q = lambda mu: K**2*mu**2 + 2*K*mu*w3 + w@w
    return [np.sqrt(-Q(mu)+0j)/K for mu in np.roots([1, -2*p, r])]
out = {}
for idx, y in enumerate(straight_rods(C)):
    m3, n3, B3 = y[2], y[5], y[8]
    rts = np.roots([K, m3, n3, B3]); nu0 = rts[np.argmin(abs(rts.imag))].real
    cp = rts[rts.imag > 0][0]
    z = newton(np.array([cp.real, abs(cp)**2, 0.05, -K*nu0]))   # small helix near the rod
    b = continue_branch(z, +1 if z[2] > 0 else -1)
    # make sure we move away from the rod (w1 increasing)
    if b[-1][2] < 0.01 or len(b) < 60:
        b = continue_branch(z, -1 if z[2] > 0 else 1)
    disc = b[:, 0]**2 - b[:, 1]; ch = np.where(np.diff(np.sign(disc)) != 0)[0]
    print('rod %d: start helix (p,r,w1,w3)=%s; steps %d; HH crossings at %s; end %s' %
          (idx+1, np.round(z, 4), len(b), [tuple(np.round(b[i], 3)) for i in ch], np.round(b[-1], 3)))
    for i in ch:
        print('   exponents before:', np.round(exps(b[i-5]), 4), ' after:', np.round(exps(b[i+5]), 4))
        zz = b[i]; print('   HH value F =', np.round(F(helix(zz[0], zz[1], [zz[2], 0, zz[3]])), 4))
    out[idx] = b
np.save('branches_by_rod.npy', np.array([out[0], out[1]], dtype=object), allow_pickle=True)
