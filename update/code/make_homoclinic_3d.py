#!/usr/bin/env python3
"""
Centrelines of homoclinic orbits in 3D (data for homoclinic-3d.html).
Integrates the frame R' = R u^ and centreline r' = R g alongside the body equations,
with the field along z. Output: homoclinic3d.json
"""

import json, os, sys, numpy as np
from scipy.integrate import solve_ivp
from scipy.spatial.transform import Rotation
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "reversible_shooting"))
import reversible_shooting as RS

def frame_to_field(B):
    b = B/np.linalg.norm(B);
    z = np.array([0, 0, 1.0])
    v = np.cross(b, z);
    s = np.linalg.norm(v)
    if s < 1e-14:
        return np.eye(3) if b[2] > 0 else np.diag([1, -1, -1.0])
    return Rotation.from_rotvec(v/s*np.arctan2(s, b@z)).as_matrix()

def centreline(rod, y0, S, n=1800):
    def f(s, Y):
        y = Y[:9];
        R = Y[9:18].reshape(3, 3);
        m, nn = y[:3], y[3:6]
        u = np.array([m[0]/rod.K, m[1]/rod.K, m[2]/rod.K3])
        g = np.array([rod.iJ*nn[0], rod.iJ*nn[1], 1 + rod.iKa*nn[2]])
        uh = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
        return np.concatenate([rod.rhs(s, y), (R@uh).ravel(), R@g])

    Y0 = np.concatenate([y0, frame_to_field(y0[6:]).ravel(), np.zeros(3)])
    ts = np.linspace(0, S, n)
    sol = solve_ivp(f, [0, S], Y0, t_eval=ts, method="DOP853", rtol=1e-11, atol=1e-12)
    r = sol.y[18:].T;
    dist = sol.y[:9].T
    return ts, r, sol.y[:9].T

out = []

# (1) integrable straight-rod homoclinic, (m, lambda) = (1, 0.3)
rod0 = np.array([0, 0, 1, 0, 0, 1, 0, 0, 0.3])
S = RS.Shooter(RS.Rod(0.0), rod0, 0.0)
g = S.guesses(np.linspace(0, np.pi, 4)[:-1], 2*np.log(1/S.d0)/S.lam.real)
T = g[0][2]
ts, r, Y = centreline(S.rod, S.start(g[0][1]), 2*T)
out.append(dict(name="straight rod, integrable (eps = 0)", s=ts, r=r, T=T,
                d=np.linalg.norm(Y - rod0, axis=1)))

# (2) helix homoclinics, eps = 0.05
rod = RS.Rod(0.05);
yh, c = RS.relative_equilibrium(rod, RS.small_helix(1, 1, 0.3, 0.1))
S = RS.Shooter(rod, yh, c)
for name, z in [("helix, 1-pulse", [0.57958, 19.9660, 1.6194]),
                ("helix, 3-pulse", [2.54681, 28.4467, 0.0445]),
                ("helix, 5-pulse", [1.86933, 36.3705, 1.6761]),
                ("helix, 7-pulse", [1.31604, 44.8861, 2.5906])]:
    z, res, _ = S.solve(z)
    ts, r, Y = centreline(rod, S.start(z[0]), 2*z[1])
    out.append(dict(name=name + " (eps = 0.05)", s=ts, r=r, T=z[1],
                    d=np.array([RS.orbit_distance(y, yh) for y in Y])))
    print(name, z, "res %.1e" % res)

for o in out:   # centre the apex (s = T) at the origin
    i = np.argmin(abs(o["s"] - o["T"]));
    o["r"] = o["r"] - o["r"][i]

json.dump([dict(name=o["name"], T=round(float(o["T"]), 4), s=np.round(o["s"], 4).tolist(),
                r=np.round(o["r"], 4).tolist(), d=[float("%.3g" % v) for v in o["d"]]) for o in out],
          open(os.path.join(HERE, "data", "homoclinic3d.json"), "w"))

# build the self-contained viewer from the template
d = json.load(open(os.path.join(HERE, "data", "homoclinic3d.json")))
for o in d:
    k = max(1, len(o["s"])//900)
    for key in ("s", "r", "d"):
        o[key] = o[key][::k]

d[0]["name"] = "straight rod, integrable (ε = 0)"
for o in d[1:]:
    o["name"] = o["name"].replace(" (eps = 0.05)", "")

TEMPLATE = os.path.join(HERE, "homoclinic_3d_template.html")
if not os.path.exists(TEMPLATE):                     # the viewer template is not in the repository yet
    sys.exit("wrote data/homoclinic3d.json; %s not found, skipping img/homoclinic-3d.html" % TEMPLATE)
html = open(TEMPLATE).read().replace("__DATA__", json.dumps(d, separators=(",", ":")))
open(os.path.join(HERE, "img", "homoclinic-3d.html"), "w").write(html.replace("(black-free curve, ε = 0)", "(ε = 0)"))
