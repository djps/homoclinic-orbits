#!/usr/bin/env python3
"""
Static 2x2 figure of the helix homoclinic orbits (eps = 0.05) in the style of
thesis Figure 6.7: gnuplot-like oblique view with the floor of the box, axial coordinate z along the long
edge of the box, full length of each orbit.  Reads data/homoclinic3d.json
(from make_homoclinic_3d.py).  Output: img/homoclinic-3d.png and .pdf
"""
import json, os, numpy as np, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

COL = ["#f47230", "#00b894", "#d28e05", "#e24d8b"]
HERE = os.path.dirname(os.path.abspath(__file__))
D = json.load(open(os.path.join(HERE, "data", "homoclinic3d.json")))[1:]          # the four helix orbits
fig = plt.figure(figsize=(12, 6.4))
for k, (o, c) in enumerate(zip(D, COL)):
    r = np.array(o["r"])
    r[:, :2] -= r[0, :2]                                 # far-field axis through x = y = 0
    z = r[:, 2] - r[0, 2]                                # arc-length-like axial coordinate from 0
    x, y = r[:, 0], r[:, 1]
    R = np.ceil(max(abs(x).max(), abs(y).max()) * 2) / 2
    ax = fig.add_subplot(2, 2, k + 1, projection="3d")
    ax.plot(z, x, y, color=c, lw=1.1)
    ax.set_xlim(0, z.max())
    ax.set_ylim(-R, R)
    ax.set_zlim(-R, R)
    ax.set_box_aspect((3.0, 1.0, 1.0), zoom=1.2)
    ax.set_yticks([-R, 0, R])
    ax.set_zticks([-R, 0, R])
    ax.view_init(elev=35, azim=-116)                     # oblique view as in thesis Fig. 6.7
    ax.set_xlabel(r"$z$", labelpad=2)
    ax.set_ylabel(r"$x$", labelpad=2)
    ax.set_zlabel(r"$y$", labelpad=2)
    ax.tick_params(labelsize=7, pad=0)
    for p in (ax.xaxis, ax.yaxis, ax.zaxis):
        p.pane.fill = False
        p.pane.set_edgecolor("none")
    zl = z.max()                                         # floor of the box, as in the thesis
    ax.plot([0, zl, zl, 0, 0], [-R, -R, R, R, -R], [-R]*5, color="0.35", lw=0.7)
    ax.grid(False)
    ax.set_title("(%s) %s, $T = %.2f$" % ("abcd"[k], o["name"].replace("helix, ", "").replace(" (eps = 0.05)", ""), o["T"]),
                 fontsize=10.5, y=0.92)
fig.suptitle(r"Reversible homoclinic orbits to a small helix: $(m,\bar\lambda)=(1,0.3)$, "
             r"$\nu=1/3$, $\varepsilon=0.05$; field along $z$", fontsize=11)
fig.subplots_adjust(left=0.0, right=0.98, top=0.93, bottom=0.02, wspace=0.0, hspace=0.0)
fig.savefig(os.path.join(HERE, "img", "homoclinic-3d.png"), dpi=200, bbox_inches="tight", pad_inches=0.15)
fig.savefig(os.path.join(HERE, "img", "homoclinic-3d.pdf"), bbox_inches="tight", pad_inches=0.15)
