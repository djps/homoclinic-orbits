#!/usr/bin/env python3
"""
Thesis Fig. 6.7 style figure of the helix homoclinic orbits at the thesis parameters
(m, lambda) = (1.7, 1/5), nu = 1/3, perturbation Rod.thesis(eps).
For each of the four smallest pulse numbers found, it draws the accepted solution
(R.accepted: |G(T)| < 1e-9, sigma_min > 0, mirror return distance <= 1e-5) with the smallest T at the chosen (eps, w1).
Reads ../data/helix_thesis.json (from helix_thesis.py).
Usage: python3 make_helix_thesis.py [eps] [w1]
Output: ../img/helix-thesis-3d.png and .pdf
"""
import json, os, sys
import numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.spatial.transform import Rotation
import reversible_shooting as R
from helix_thesis import shooter

HERE = os.path.dirname(os.path.abspath(__file__))
EPS = float(sys.argv[1]) if len(sys.argv) > 1 else 1e-2
W1 = float(sys.argv[2]) if len(sys.argv) > 2 else 0.1
COL = ["#257de0", "#f47230", "#00b894", "#e24d8b"]


def frame_to_field(B):
    b, z = B/np.linalg.norm(B), np.array([0, 0, 1.0])
    v = np.cross(b, z)
    s = np.linalg.norm(v)
    if s < 1e-14:
        return np.eye(3) if b[2] > 0 else np.diag([1, -1, -1.0])
    return Rotation.from_rotvec(v/s*np.arctan2(s, b@z)).as_matrix()


def centreline(rod, y0, S, n=3000):
    """Frame R' = R u^, centreline r' = R g, with the field along z."""
    def f(s, Y):
        y, Rm = Y[:9], Y[9:18].reshape(3, 3)
        m, nn = y[:3], y[3:6]
        u = np.array([m[0]/rod.K, m[1]/rod.K, m[2]/rod.K3])
        g = np.array([rod.iJ*nn[0], rod.iJ*nn[1], 1 + rod.iKa*nn[2]])
        uh = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]])
        return np.concatenate([rod.rhs(s, y), (Rm@uh).ravel(), Rm@g])
    Y0 = np.concatenate([y0, frame_to_field(y0[6:]).ravel(), np.zeros(3)])
    sol = solve_ivp(f, [0, S], Y0, t_eval=np.linspace(0, S, n), method="DOP853", rtol=1e-11, atol=1e-12)
    return sol.y[18:].T


def main():
    D = json.load(open(os.path.join(HERE, "..", "data", "helix_thesis.json")))
    sel = [o for o in D["orbits"] if o["eps"] == EPS and o["w1"] == W1 and R.accepted(o)]
    picks = [min((o for o in sel if o["pulses"] == p), key=lambda o: o["T"])
             for p in sorted({o["pulses"] for o in sel})[:4]]
    S = shooter(EPS, W1)
    fig = plt.figure(figsize=(12, 6.4))
    for k, (o, col) in enumerate(zip(picks, COL)):
        r = centreline(S.rod, S.start(o["delta"]), 2*o["T"])
        # helix axis along z: rotate the chord between the mean positions of the two far-field ends
        nb = len(r)//20
        a0, a1 = r[:nb].mean(axis=0), r[-nb:].mean(axis=0)
        r = (r - a0)@frame_to_field(a1 - a0).T
        z = r[:, 2] - r[0, 2]
        x, y = r[:, 0], r[:, 1]
        Rr = np.ceil(max(abs(x).max(), abs(y).max())*2)/2
        ax = fig.add_subplot(2, 2, k + 1, projection="3d")
        ax.plot(z, x, y, color=col, lw=1.1)
        ax.set_xlim(0, z.max()); ax.set_ylim(-Rr, Rr); ax.set_zlim(-Rr, Rr)
        ax.set_box_aspect((3.0, 1.0, 1.0), zoom=1.2)
        ax.set_yticks([-Rr, 0, Rr]); ax.set_zticks([-Rr, 0, Rr])
        ax.view_init(elev=35, azim=-116)                 # thesis Fig. 6.7 view
        ax.set_xlabel(r"$z$", labelpad=2); ax.set_ylabel(r"$x$", labelpad=2); ax.set_zlabel(r"$y$", labelpad=2)
        ax.tick_params(labelsize=7, pad=0)
        for p in (ax.xaxis, ax.yaxis, ax.zaxis):
            p.pane.fill = False
            p.pane.set_edgecolor("none")
        zl = z.max()
        ax.plot([0, zl, zl, 0, 0], [-Rr, -Rr, Rr, Rr, -Rr], [-Rr]*5, color="0.35", lw=0.7)
        ax.grid(False)
        ax.set_title("(%s) %d-pulse, $T = %.2f$" % ("abcd"[k], o["pulses"], o["T"]), fontsize=10.5, y=0.92)
    fig.suptitle(r"Reversible homoclinic orbits to a small helix: $(m,\bar\lambda)=(1.7,1/5)$, $\nu=1/3$, "
                 r"$\varepsilon=%g$, helix amplitude $%g$; field along $z$" % (EPS, W1), fontsize=11)
    fig.subplots_adjust(left=0.0, right=0.98, top=0.93, bottom=0.02, wspace=0.0, hspace=0.0)
    img = os.path.join(HERE, "..", "img", "helix-thesis-3d")
    fig.savefig(img + ".png", dpi=200, bbox_inches="tight", pad_inches=0.15)
    fig.savefig(img + ".pdf", bbox_inches="tight", pad_inches=0.15)
    print("wrote", img + ".png/.pdf:", [(o["pulses"], round(o["T"], 3)) for o in picks])


if __name__ == "__main__":
    main()
