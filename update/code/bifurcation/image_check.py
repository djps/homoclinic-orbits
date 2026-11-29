import numpy as np
from leaf import *
rng = np.random.default_rng(5)
def random_leaf_state():
    b = np.sqrt(C[2]); B = b*rng.normal(size=3); B *= b/np.linalg.norm(B)
    nper = rng.normal(size=3)*rng.uniform(0,3); nper -= (nper@B)/C[2]*B
    n = C[1]/C[2]*B + nper
    mper = rng.normal(size=3)*rng.uniform(0,3); mper -= (mper@B)/C[2]*B
    m = (C[0] - 0.5*n@n)/C[2]*B + mper
    return np.concatenate([m, n, B])
def Pmin(Fv):
    c = Pcoef_from(Fv, C); d = np.polyder(c)
    xs = [r.real for r in np.roots(d) if abs(r.imag) < 1e-9]
    return min(np.polyval(c, x) for x in xs)
m3s = 1.5; pts = []
while len(pts) < 4000:
    y = random_leaf_state()
    if abs(y[2] - m3s) < 0.01:
        f = F(y); pts.append(f)
pts = np.array(pts)
mins = np.array([Pmin(f) for f in pts])
print('min over sampled states of min_R P: %.2e (must be >= 0)' % mins.min())
np.save('slice_pts.npy', pts)
# fill test: grid points with P>=0 and the nearest sampled state
Hs = np.linspace(pts[:,0].min()-0.5, pts[:,0].min()+6, 60); Is = np.linspace(pts[:,2].min()-1, pts[:,2].max()+1, 60)
inside = [(h, i) for h in Hs for i in Is if Pmin(np.array([h, m3s, i])) > 0.05]
d = [np.min(np.hypot(pts[:,0]-h, pts[:,2]-i)) for h, i in inside[:400]]
print('grid points inside {P>0.05} tested: %d, largest distance to a sampled state: %.3f' % (len(d), max(d)))
