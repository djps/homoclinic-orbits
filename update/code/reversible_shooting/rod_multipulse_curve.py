"""
Continue the 3-pulse homoclinic orbit of the straight rod (lambda, eps) = (0.3, 0.016927)
in lambda: a curve eps(lambda) of codimension-one orbits.  Output: ../data/curve3.json
"""

import numpy as np, reversible_shooting as R, json
from scipy.optimize import root

def F(z,B3):
    return R.Shooter(R.Rod(z[2]), np.array([0,0,1,0,0,1,0,0,B3]), 0.0, phase_ref=3).residual([0.0, z[0], z[1]])

pts = []

for direction, Bs in [(+1,np.arange(0.300,0.3601,0.005)), (-1,np.arange(0.300,0.2599,-0.0025))]:
    zz = np.array([32.5502071,-1.64892211,0.0169265377])
    zp = None
    Bp = None
    for B3 in Bs:
        g=zz if zp is None else zz+(zz-zp)
        s=root(lambda q: F(q, B3), g, method='hybr', options=dict(xtol=1e-12))
        r=np.abs(s.fun).max()
        if r>1e-9 or s.x[2]<=0:
            s=root(lambda q: F(q, B3), zz, method='hybr', options=dict(xtol=1e-12))
            r=np.abs(s.fun).max()
        print('lambda=%.4f eps=%.6f T=%.4f res=%.1e'%(B3,s.x[2],s.x[0],r), flush=True)
        if r>1e-9 or s.x[2]<=0: break
        zp, zz = zz, s.x;
        pts.append([B3,*s.x])
json.dump(pts, open('../data/curve3.json','w'))
