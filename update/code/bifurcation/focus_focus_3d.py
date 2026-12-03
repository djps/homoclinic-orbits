#!/usr/bin/env python3
"""Full-page 3D sketch of a focus-focus x centre equilibrium (linear flow, schematic), for the paper's appendix.

(a) The focus-focus block R^4 = W^u (+) W^s, projected to R^3: W^u is drawn as the horizontal plane, W^s as a
    vertical plane. Orbits in W^u spiral out, e^{(kappa + i omega) t}; orbits in W^s spiral in,
    e^{(-kappa + i omega) t}; both rotate at the same omega. In R^4 the planes meet only at the rod; the line
    they share in the picture is an artefact of the projection. A generic orbit near the rod comes in close to
    W^s, turns, and leaves close to W^u.
(b) The unstable plane together with one axis of the centre (spectator) plane E^c: an orbit with a small
    spectator amplitude spirals out in W^u while oscillating at Omega across it, and the centre plane itself
    (drawn at the side) carries closed orbits.
Rates are those of the rod (m, lambda) = (1, 0.3), nu = 1/3: kappa = 0.8182, omega = 1.0304, Omega = 0.9392,
with time compressed for legibility.

Output: ../img/focus-focus-3d.{png,pdf}
"""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from mpl_toolkits.mplot3d.art3d import Poly3DCollection

HERE = os.path.dirname(os.path.abspath(__file__))
IMG = os.path.join(HERE, "..", "img")
C_U, C_S, C_C = "#4a7fb5", "#e8a33d", "#2e8b57"
KAP, OM, OMC = 0.8182, 1.0304, 0.9392
k, o = 0.25, 2.5*OM/OM            # displayed growth and turning rates (time compressed)


def plane(ax, corners, color):
    ax.add_collection3d(Poly3DCollection([corners], facecolor=color, alpha=0.12, edgecolor=color, lw=0.8))


def arrow(ax, p, q, color):
    ax.quiver(*p, *(np.array(q) - np.array(p)), color=color, arrow_length_ratio=0.5, lw=1.6)


fig = plt.figure(figsize=(8.3, 11.0))

# ---------------------------------------------------------------- (a) focus-focus block
ax = fig.add_subplot(2, 1, 1, projection="3d", computed_zorder=False)
R = 2.0
plane(ax, [(-R, -R, 0), (R, -R, 0), (R, R, 0), (-R, R, 0)], C_U)       # W^u: z = 0
plane(ax, [(0, -R, -R), (0, R, -R), (0, R, R), (0, -R, R)], C_S)       # W^s: x = 0
t = np.linspace(-9, 0.0, 1500)
for ph in (0, np.pi):
    r = 1.9*np.exp(k*t)
    x, y = r*np.cos(o*t + ph), r*np.sin(o*t + ph)
    ax.plot(x, y, 0*t, color=C_U, lw=1.5)
    arrow(ax, (x[-60], y[-60], 0), (x[-30], y[-30], 0), C_U)          # outward
    ax.plot(0*t, x, y, color=C_S, lw=1.5)
    arrow(ax, (0, x[-30], y[-30]), (0, x[-60], y[-60]), C_S)          # inward
# a generic nearby orbit: in along W^s, out along W^u (hyperbolic passage, schematic)
s = np.linspace(-9, 9, 1600)
a_in, a_out = 1.8*np.exp(-k*(s + 9)), 1.8*np.exp(k*(s - 9))
ax.plot(a_out*np.cos(o*s) + 0.12, a_out*np.sin(o*s) + 0.12*0, a_in*np.sin(o*s) + 0.12, color="0.2", lw=1.1, ls="--")
ax.plot([0], [0], [0], "o", color="k", ms=7, zorder=10)
ax.text2D(0.52, 0.47, "rod", transform=ax.transAxes, fontsize=11)
ax.text2D(0.66, 0.30, r"$W^u$: spirals out, $e^{(\bar\kappa+\mathrm{i}\bar\omega)t}$", transform=ax.transAxes, color=C_U, fontsize=12)
ax.text2D(0.08, 0.82, r"$W^s$: spirals in, $e^{(-\bar\kappa+\mathrm{i}\bar\omega)t}$", transform=ax.transAxes, color=C_S, fontsize=12)
ax.text2D(0.05, 0.12, "dashed: a nearby orbit, in along $W^s$, out along $W^u$", transform=ax.transAxes, color="0.2", fontsize=10)
ax.set_xlim(-R, R); ax.set_ylim(-R, R); ax.set_zlim(-R, R)
ax.set_axis_off()
ax.view_init(elev=22, azim=-52)
ax.set_box_aspect(None, zoom=1.15)
ax.set_title("(a) the focus–focus block $\\mathbb{R}^4=W^u\\oplus W^s$, projected to $\\mathbb{R}^3$\n"
             "(both planes rotate at the same $\\bar\\omega$; in $\\mathbb{R}^4$ they meet only at the rod)",
             fontsize=11)

# ---------------------------------------------------------------- (b) with the centre direction
ax = fig.add_subplot(2, 1, 2, projection="3d", computed_zorder=False)
plane(ax, [(-R, -R, 0), (R, -R, 0), (R, R, 0), (-R, R, 0)], C_U)
t = np.linspace(-9, 0.0, 3000)
r = 1.9*np.exp(k*t)
ax.plot(r*np.cos(o*t), r*np.sin(o*t), 0*t, color=C_U, lw=1.2, alpha=0.6)
amp = 0.45
z = amp*np.cos(o*OMC/OM*t)
ax.plot(r*np.cos(o*t), r*np.sin(o*t), z, color="k", lw=1.3)
ax.plot(r*np.cos(o*t), r*np.sin(o*t), 0*t + amp, color=C_C, lw=0.6, ls=":")
ax.plot(r*np.cos(o*t), r*np.sin(o*t), 0*t - amp, color=C_C, lw=0.6, ls=":")
# the centre plane at the side, with closed orbits
th = np.linspace(0, 2*np.pi, 200)
cx, cy = 0.0, 2.9
plane(ax, [(cx - 1, cy, -1), (cx + 1, cy, -1), (cx + 1, cy, 1), (cx - 1, cy, 1)], C_C)
for a_ in (0.35, 0.65, 0.95):
    ax.plot(cx + a_*np.cos(th), cy + 0*th, a_*np.sin(th), color=C_C, lw=1.4)
arrow(ax, (cx + 0.95, cy, 0), (cx + 0.95*np.cos(0.4), cy, 0.95*np.sin(0.4)), C_C)
ax.plot([0], [0], [0], "o", color="k", ms=7, zorder=10)
ax.plot([0, 0], [0, 0], [-1.2, 1.2], color=C_C, lw=1.0)
ax.text(0.05, 0.05, 1.3, "spectator axis", color=C_C, fontsize=10)
ax.text(cx - 1.0, cy, 1.25, r"$E^c$: closed orbits at $\bar\Omega$", color=C_C, fontsize=11)
ax.text(R*0.5, -R*1.05, -0.2, r"$W^u$", color=C_U, fontsize=12)
ax.text2D(0.03, 0.70, "black: an orbit leaving along $W^u$\nwith a small spectator amplitude:\n"
        "it spirals out at $\\bar\\kappa,\\bar\\omega$ and\noscillates across $W^u$ at $\\bar\\Omega$",
        transform=ax.transAxes, fontsize=10)
ax.set_xlim(-R, R); ax.set_ylim(-R, cy + 0.5); ax.set_zlim(-1.6, 1.6)
ax.set_axis_off()
ax.view_init(elev=24, azim=-60)
ax.set_box_aspect((2*R, cy + 0.5 + R, 3.2), zoom=1.1)
ax.set_title("(b) the unstable plane and the centre (spectator) direction\n"
             "(a homoclinic orbit has zero spectator amplitude; perturbations excite it)", fontsize=11)

fig.subplots_adjust(left=0, right=1, top=0.96, bottom=0.01, hspace=0.08)
for ext in ("png", "pdf"):
    fig.savefig(os.path.join(IMG, "focus-focus-3d." + ext), dpi=200)
