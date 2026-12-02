#!/usr/bin/env python3
"""
Reversible Mel'nikov function of the helix homoclinic family (todo task 4).

Rod (1, 1, 0.3), helix amplitude w1 = 0.1, perturbation Rod(eps): H = H0 + eps H1,
H1 = (2 (n1^2 + n2^2) + n3^2)/2.  The integrable flow (eps = 0) has the extra integral
    I2 = m.n + K B3,
and along the perturbed flow dI2/ds = eps {I2, H1} with {I2, H1} = m.(B x h), h = dH1/dn.

At eps = 0 the unstable manifold of the helix's twist orbit coincides with the stable one: every orbit
    gamma_delta,  gamma_delta(0) = y_h + d0 Re(e^{i delta} v)   (phase_ref = 3)
is homoclinic.  The splitting of the manifolds for eps > 0, measured in I2, is eps M(delta) + O(eps^2) with
    M(delta) = int_{-inf}^{inf} {I2, H1}(gamma_delta(s)) ds.
Reversibility (I2 and H1 are R_a-invariant) makes M odd about each reversible member delta*, the orbits
A and B, which persist for every eps.  M'(delta*) sets the angle between W^u and W^s there:
the stable tangent is the unstable one tilted by eps M'(delta*) P grad I2/|P grad I2|^2 (P: projection
onto the level set of the Casimirs, H and m3).  Inserting this into the columns of R.transversality gives
the first-order prediction of sigma_min, compared here with sigma_min of the solved orbits at eps > 0.

Output: ../data/melnikov.json, ../img/melnikov.{png,pdf}
"""
import json, os
import numpy as np
from scipy.integrate import solve_ivp
from scipy.signal import argrelmin
import reversible_shooting as R
import helix_continuation as HC

HERE = os.path.dirname(os.path.abspath(__file__))
DATA, IMG = os.path.join(HERE, "..", "data"), os.path.join(HERE, "..", "img")
IJF = 2.0                                       # Rod(eps): 1/J = 2 eps, 1/K_a = eps
EPS_CHECK = [0.005, 0.01, 0.02, 0.05]


def I2(y):
    return y[:3]@y[3:6] + R.K*y[8]


def gradI2(y):
    return np.r_[y[3:6], y[:3], 0.0, 0.0, R.K]


def bracket(y):
    """{I2, H1}(y) = m.(B x dH1/dn)."""
    m, n, B = y[:3], y[3:6], y[6:]
    return m@np.cross(B, np.array([IJF*n[0], IJF*n[1], n[2]]))


def M_of_delta(S, delta, smax=80.0):
    """Integral of {I2, H1} along the eps = 0 orbit from start(delta) up to its return to the helix
    (the closest approach to the helix's twist orbit after the excursion)."""
    rhs = lambda s, z: np.r_[S.rod.rhs(s, z[:9]), bracket(z[:9])]
    sol = solve_ivp(rhs, [0, smax], np.r_[S.start(delta), 0.0], method="DOP853", rtol=1e-12, atol=1e-13,
                    dense_output=True)
    ts = np.linspace(0, smax, 8001)
    Y = sol.sol(ts)
    D = np.array([R.orbit_distance(Y[:9, k], S.yh) for k in range(len(ts))])
    far = np.argmax(D > 0.1*D.max())                # after leaving the helix
    k = far + np.argmin(D[far:])                    # first return (the global minimum beyond the excursion)
    mins = argrelmin(D)[0]
    mins = mins[(mins > far) & (D[mins] < 1e-3)]
    if len(mins):
        k = mins[0]
    return Y[9, k], ts[k], D[k]


def predicted_sigma(S0, z0, eps, Mp):
    """sigma_min of R.transversality's column set at the eps = 0 reversible orbit z0, with the stable
    tangent tilted by eps M'(delta*) P grad I2/|P grad I2|^2."""
    d, T, a = z0
    h = 1e-6
    yT = lambda dd: S0.rod.flow(S0.start(dd), T).y[:, -1]
    p = yT(d)
    td = (yT(d + h) - yT(d - h))/(2*h)
    G = R.jac(lambda y: np.r_[R.casimirs(y), S0.rod.H(y), y[2]], p)
    Q, _ = np.linalg.qr(G.T)
    P = np.eye(9) - Q@Q.T
    g = P@gradI2(p)
    sigma = []
    for e in np.atleast_1d(eps):
        b = R.reflect(a)@td + e*Mp*g/(g@g)
        cols = [S0.rod.rhs(0, p), R.Xm3(p), td, b]
        Mx = np.column_stack([P@v/np.linalg.norm(P@v) for v in cols])
        sigma.append(np.linalg.svd(Mx, compute_uv=False)[-1])
    return np.array(sigma), dict(td=float(np.linalg.norm(td)), gradI2=float(np.linalg.norm(g)))


def solve_family(name, eps_list):
    """Reversible orbit `name` (A or B) continued in eps from 0.05 (natural steps), phase_ref = 3."""
    z = HC.to_ref(HC.STARTS[name])
    out = {}
    path = sorted(set(np.r_[np.geomspace(0.05, 0.005, 12), eps_list]), reverse=True) + [0.0]
    for e in path:
        S = HC.shooter(float(e))
        z, r, sv = S.solve(z)
        assert r < 1e-9, (name, e, r)
        out[float(e)] = (list(z), S)
    return out


def main():
    S0 = HC.shooter(0.0)
    fam = {n: solve_family(n, EPS_CHECK) for n in ("1-pulse A", "1-pulse B")}
    dstar = {n: fam[n][0.0][0][0] for n in fam}
    print("reversible orbits at eps = 0:", {n: np.round(fam[n][0.0][0], 6).tolist() for n in fam}, flush=True)

    # M(delta) on a grid
    deltas = np.linspace(0, 2*np.pi, 145)
    Ms = []
    for d in deltas:
        Mv, s_ret, dist = M_of_delta(S0, d)
        Ms.append((d, Mv, s_ret, dist))
    Ms = np.array(Ms)
    print("M(delta): range [%.4g, %.4g], return distance <= %.1e" % (Ms[:, 1].min(), Ms[:, 1].max(), Ms[:, 3].max()))

    res = dict(rod=HC.ROD0, w1=0.1, perturbation="Rod(eps): 1/J = 2 eps, 1/K_a = eps", d0=S0.d0,
               grid=Ms.tolist(), orbits={})
    for n in fam:
        d0_, T0, a0 = fam[n][0.0][0]
        hd = 1e-3
        Mm, Mc, Mpl = (M_of_delta(S0, d0_ + k*hd)[0] for k in (-1, 0, 1))
        Mp = (Mpl - Mm)/(2*hd)
        # oddness about delta*: M(d* + x) + M(d* - x) for a few x
        odd = [(x, M_of_delta(S0, d0_ + x)[0], M_of_delta(S0, d0_ - x)[0]) for x in (0.1, 0.3, 0.6, 1.0)]
        sig_pred, geo = predicted_sigma(S0, fam[n][0.0][0], np.array(EPS_CHECK), Mp)
        sig_num = []
        for e in EPS_CHECK:
            z, S = fam[n][e]
            sig_num.append(R.transversality(S, z)[-1])
        res["orbits"][n] = dict(z0=list(map(float, fam[n][0.0][0])), M_at_dstar=Mc, Mprime=Mp, odd=odd,
                                eps=EPS_CHECK, sigma_pred=sig_pred.tolist(), sigma_num=sig_num, **geo)
        print("%s: delta*=%.5f T=%.4f a=%.4f   M(delta*)=%.2e   M'(delta*)=%.5f" % (n, d0_, T0, a0, Mc, Mp))
        for x, mp_, mm_ in odd:
            print("    x=%.1f  M(d*+x)=%+.5f  M(d*-x)=%+.5f  sum=%.1e" % (x, mp_, mm_, mp_ + mm_))
        for e, sp, sn in zip(EPS_CHECK, sig_pred, sig_num):
            print("    eps=%-6g sigma_min predicted %.4e (%.4f eps)  computed %.4e (%.4f eps)  ratio %.4f"
                  % (e, sp, sp/e, sn, sn/e, sn/sp))
    json.dump(res, open(os.path.join(DATA, "melnikov.json"), "w"), indent=1)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ax[0].plot(Ms[:, 0], Ms[:, 1], color="#257de0", lw=1.4)
    ax[0].axhline(0, color="0.6", lw=0.6)
    for n, c in zip(fam, ("#f47230", "#00b894")):
        ax[0].axvline(dstar[n] % (2*np.pi), color=c, lw=0.9, ls="--", label=r"$\delta^*$ " + n[-1])
    ax[0].set(xlabel=r"$\delta$", ylabel=r"$M(\delta)$")
    ax[0].set_title(r"(a) Mel'nikov function $\int\{I_2,H_1\}(\gamma_\delta)\,ds$, $\varepsilon=0$", fontsize=10, loc="left")
    ax[0].legend(frameon=False, fontsize=8)
    for n, c in zip(fam, ("#f47230", "#00b894")):
        o = res["orbits"][n]
        ax[1].plot(EPS_CHECK, np.array(o["sigma_num"])/EPS_CHECK, "o-", color=c, lw=1.3, label="computed, " + n[-1])
        ax[1].plot(EPS_CHECK, np.array(o["sigma_pred"])/EPS_CHECK, "x--", color=c, lw=1.0,
                   label=r"Mel'nikov, " + n[-1])
    ax[1].set(xscale="log", xlabel=r"$\varepsilon$", ylabel=r"$\sigma_{\min}/\varepsilon$")
    ax[1].set_title(r"(b) transversality: computed vs $M'(\delta^*)$ prediction", fontsize=10, loc="left")
    ax[1].legend(frameon=False, fontsize=8)
    for a in ax:
        for s in ("top", "right"):
            a.spines[s].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(IMG, "melnikov.png"), dpi=170)
    fig.savefig(os.path.join(IMG, "melnikov.pdf"))


if __name__ == "__main__":
    main()
