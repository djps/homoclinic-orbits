import numpy as np
from leaf import *
def G(z):  # z = (p, r, w1, w3)
    p, r, w1, w3 = z; return casimirs(helix(p, r, [w1, 0, w3])) - C
def JG(z, h=1e-7):
    return np.column_stack([(G(z+h*e)-G(z-h*e))/(2*h) for e in np.eye(4)])
def tangent(z, prev=None):
    t = np.linalg.svd(JG(z))[2][-1]
    if prev is not None and t@prev < 0: t = -t
    return t
def continue_branch(z0, direction, ds=0.01, nmax=4000):
    z = z0.copy(); t = direction*tangent(z); pts = [z.copy()]
    for k in range(nmax):
        zp = z + ds*t
        for _ in range(20):                     # Newton on G=0 and (z-zp).t=0
            A = np.vstack([JG(zp), t]); b = np.concatenate([G(zp), [0]])
            dz = np.linalg.solve(A, -b); zp = zp + dz
            if np.linalg.norm(dz) < 1e-13: break
        t = tangent(zp, t); z = zp; pts.append(z.copy())
        if z[2] < 0:            # w1 crossed zero: straight rod reached
            break
        if np.abs(z).max() > 50: break
    return np.array(pts)
z0 = np.array([-0.3, 0.8, 0.3, 0.9])
branches = [continue_branch(z0, s) for s in (1, -1)]
np.save('helix_branches.npy', np.array(branches, dtype=object), allow_pickle=True)
for s, b in zip((+1,-1), branches):
    disc = b[:,0]**2 - b[:,1]
    ch = np.where(np.diff(np.sign(disc)) != 0)[0]
    print('direction %+d: %d steps; end (p,r,w1,w3)=%s' % (s, len(b), np.round(b[-1],4)))
    print('   p^2-r: start %.3f  end %.3f ; sign changes at steps %s' % (disc[0], disc[-1], ch))
    for i in ch:
        z = b[i]; print('     HH crossing near (p,r,w1,w3)=%s, F=%s' % (np.round(z,4), np.round(F(helix(z[0],z[1],[z[2],0,z[3]])),4)))
    print('   end F =', np.round(F(helix(b[-1][0],b[-1][1],[b[-1][2],0,b[-1][3]])),4))
