import numpy as np
from scipy.optimize import least_squares
from leaf import *
from image_check import Pmin, random_leaf_state
rng = np.random.default_rng(11)
def hit(target):
    best = None
    for _ in range(30):
        y0 = random_leaf_state()
        r = least_squares(lambda y: np.concatenate([F(y)-target, casimirs(y)-C]), y0, xtol=1e-14, ftol=1e-14, gtol=1e-14)
        if best is None or r.cost < best.cost: best = r
        if r.cost < 1e-20: break
    return np.sqrt(2*best.cost)
ok = bad = 0; worst = 0
while ok + bad < 40:
    t = np.array([rng.uniform(-2, 12), rng.uniform(-3, 3), rng.uniform(-8, 10)])
    if Pmin(t) <= 0.02: continue
    e = hit(t); worst = max(worst, e)
    if e < 1e-8: ok += 1
    else: bad += 1; print('  missed', np.round(t,3), 'residual %.1e' % e)
print('targets with min_R P > 0 realised: %d / %d  (worst residual %.1e)' % (ok, ok+bad, worst))
