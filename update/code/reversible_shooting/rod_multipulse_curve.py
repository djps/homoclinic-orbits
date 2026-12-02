"""
Continue the N-pulse homoclinic orbits of the straight rod in lambda: curves eps(lambda) of
codimension-one orbits (todo task 2).  Unknowns x = (T, a, eps, lambda), three reversibility
conditions, pseudo-arclength (continuation.py) so that folds in lambda are passed.

Starting points: every zero in ../data/comp2_lam*_eps*.json (rod_multipulse.py), or a single
point given on the command line.  Curves found from several zeros are merged.
The continuation variable is log(eps) (so the approach to eps = 0 is a straight run in
(log eps, T)); everything stored uses eps.  Each curve is followed both ways until eps < EPS_END (the end point lambda_0 on eps = 0 is then
extrapolated), T > TMAX, lambda leaves [LMIN, LMAX], or the step fails.

Usage: python3 rod_multipulse_curve.py                       (all zeros)
       python3 rod_multipulse_curve.py T a eps lambda        (one point, e.g. 32.5502 -1.6489 0.016927 0.3)
Output: ../data/rod_curves.json  (../data/curve3.json, used by make_rod_multipulse.py, is left as it is)
"""
import glob, json, os, sys
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import reversible_shooting as R
import continuation as C
from rod_multipulse import npulse

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(HERE, "..", "data")
EPS_END, TMAX, LMIN, LMAX = 3e-4, 160.0, 0.12, 0.6
SCALE = np.array([5.0, 0.5, 0.3, 0.01])            # unknowns (T, a, log eps, lambda)


def F(x):
    T, a, leps, lam = x
    eps = np.exp(leps)
    S = R.Shooter(R.Rod(eps), np.array([0, 0, 1, 0, 0, 1, 0, 0, lam]), 0.0, phase_ref=3)
    return S.residual([0.0, T, a])


def stop(x):
    T, a, leps, lam = x
    eps = np.exp(leps)
    if eps < EPS_END:
        return "eps -> 0"
    if T > TMAX:
        return "T > Tmax"
    if not LMIN < lam < LMAX:
        return "lambda out of range"
    return None


def follow_both(z):
    """z = (T, a, eps, lambda) -> curve dict with points ordered along the curve."""
    branches = []
    for d in (-1, +1):
        pts, reason, folds = C.follow(F, [z[0], z[1], np.log(z[2]), z[3]], SCALE, param=3, direction=d, ds=0.5, ds_max=3.0,
                                      ds_min=2e-2, nmax=160, stop=stop, tol=5e-9)
        branches.append((pts, reason, folds))
    E = lambda x: [x[0], x[1], float(np.exp(x[2])), x[3]]        # back to eps
    branches = [([C.Point(p, x=np.array(E(p.x))) for p in pts], reason, [E(f["x"]) for f in folds])
                for pts, reason, folds in branches]
    (p1, r1, f1), (p2, r2, f2) = branches
    X = [list(p.x) for p in p1[::-1]] + [list(p.x) for p in p2[1:]]
    res = [p.res for p in p1[::-1]] + [p.res for p in p2[1:]]
    n0 = npulse(z[2], 2*z[0], z[3])[0]
    ends = []
    for pts, reason in ((p1, r1), (p2, r2)):
        x = pts[-1].x
        ends.append(dict(reason=reason, x=list(x), pulses=npulse(x[2], 2*x[0], x[3])[0]))
    l0 = [l for pts, reason in ((p1, r1), (p2, r2)) if reason == "eps -> 0"
          for l in [lambda0([p.x for p in pts])] if l]
    return dict(start=list(z), pulses=n0, x=X, res=res, ends=ends, lambda0=l0,
                folds=f1 + f2)


def lambda0(X):
    """Extrapolate the end point on eps = 0 from the points of one branch end with eps < 3e-3:
    least squares lambda = l0 + b sqrt(eps) + c eps (the curves meet eps = 0 tangentially).
    Returns None if there are too few such points."""
    P = np.array(X)
    P = P[P[:, 2] < 3e-3]
    if len(P) < 4:
        return None
    P = P[np.argsort(P[:, 2])][:12]
    A = np.column_stack([np.ones(len(P)), np.sqrt(P[:, 2]), P[:, 2]])
    coef = np.linalg.lstsq(A, P[:, 3], rcond=None)[0]
    return dict(lambda0=coef[0], eps_min=P[0, 2], lambda_at_eps_min=P[0, 3],
                slope_T_vs_log_inv_eps=np.polyfit(np.log(1/P[:, 2]), P[:, 0], 1)[0])


def on_curve(z, curve, rtol=0.05, Ttol=0.5):
    """Is the point z = (T, a, eps, lambda) on an already computed curve?  Interpolate the curve's
    (eps, T) linearly on every segment that brackets z's lambda and compare."""
    X = np.array(curve["x"])
    for p, q in zip(X[:-1], X[1:]):
        if (p[3] - z[3])*(q[3] - z[3]) <= 0 and p[3] != q[3]:
            w = (z[3] - p[3])/(q[3] - p[3])
            e, T = p[2] + w*(q[2] - p[2]), p[0] + w*(q[0] - p[0])
            if abs(e - z[2]) < rtol*z[2] and abs(T - z[0]) < Ttol:
                return True
    return False


def zeros_from_scans():
    Z = []
    for f in sorted(glob.glob(os.path.join(DATA, "comp2_lam*_eps*.json"))):
        lam = float(os.path.basename(f).split("_")[1][3:])
        for b in json.load(open(f)):
            for T, a, eps, res, n in b["zeros"]:
                if res < 1e-9 and eps > EPS_END:
                    z = [T, a, eps, lam]
                    if not any(abs(z[0] - y[0]) < 1e-3 and abs(z[2] - y[2]) < 1e-6*max(1, z[2]) and z[3] == y[3]
                               for y in Z):
                        Z.append(z)
    return Z


def _worker(k, z, q):
    try:
        q.put((k, follow_both(z)))
    except Exception as e:                                  # report, do not hang the scheduler
        q.put((k, dict(error=repr(e))))


def _close(z, y):
    return abs(z[0] - y[0]) < 0.5 and abs(z[2] - y[2]) < 0.05*z[2] and abs(z[3] - y[3]) < 1e-9


def main():
    """Each zero runs in its own process as soon as a worker is free; every finished curve is saved
    at once; a curve still running after TLIM_MIN minutes is stopped (and listed in the log).
    Curves already in rod_curves.json are kept and their zeros skipped (use --fresh to start over)."""
    import multiprocessing as mp, queue, time
    args = [a for a in sys.argv[1:] if not a.startswith("--")]
    opts = dict(a[2:].split("=") for a in sys.argv[1:] if a.startswith("--") and "=" in a)
    tlim = 60*float(opts.get("tlim", 60))
    nw = int(opts.get("workers", min(12, os.cpu_count())))
    out = os.path.join(DATA, "rod_curves.json")
    merged = [] if "--fresh" in sys.argv or not os.path.exists(out) else json.load(open(out))
    Z = [[float(v) for v in args]] if len(args) == 4 else zeros_from_scans()
    Z = sorted(Z, key=lambda z: z[0])
    print("%d starting zeros, %d curves already computed, %d workers, %.0f min per curve"
          % (len(Z), len(merged), nw, tlim/60), flush=True)

    def save():
        json.dump(merged, open(out, "w"))

    def absorb(z):
        dup = [m for m in merged if on_curve(z, m)]
        if dup:
            if z not in dup[0].setdefault("also_from", []) and z != dup[0]["start"]:
                dup[0]["also_from"].append(z)
            return True
        return False

    q, running, k, timed_out = mp.Queue(), {}, 0, []
    while Z or running:
        # launch: first pending zero not on a finished curve and not next to a running one
        launched = True
        while launched and len(running) < nw:
            launched = False
            for z in list(Z):
                if absorb(z):
                    Z.remove(z)
                    save()
                    continue
                if any(_close(z, r[1]) for r in running.values()):
                    continue
                Z.remove(z)
                p = mp.Process(target=_worker, args=(k, z, q))
                p.start()
                running[k] = (p, z, time.time())
                k += 1
                launched = True
                break
        try:
            j, c = q.get(timeout=10)
        except queue.Empty:
            j = None
        if j is not None and j in running:
            p, z, t0 = running.pop(j)
            p.join()
            if "error" in c:
                print("  curve from lambda=%.3f eps=%.4g T=%.2f FAILED: %s" % (z[3], z[2], z[0], c["error"]),
                      flush=True)
            else:
                if not absorb(z) and not absorb(c["start"]):
                    merged.append(c)
                save()
                print("  curve from lambda=%.3f eps=%.4g T=%.2f done (%d points, %.0f min)"
                      % (z[3], z[2], z[0], len(c["x"]), (time.time() - t0)/60), flush=True)
        for j, (p, z, t0) in list(running.items()):
            if time.time() - t0 > tlim:
                p.terminate()
                p.join()
                running.pop(j)
                timed_out.append(z)
                print("  curve from lambda=%.3f eps=%.4g T=%.2f TIMED OUT" % (z[3], z[2], z[0]), flush=True)
    save()
    if timed_out:
        print("timed out: %s" % json.dumps(timed_out), flush=True)
    for k, c in enumerate(merged):
        X = np.array(c["x"])
        print("curve %d: %d-pulse at start (lambda=%.3f, eps=%.4g, T=%.2f); %d points, lambda in [%.4f, %.4f], "
              "eps in [%.2e, %.3f], max res %.0e, %d folds in lambda, also from %d other zeros"
              % (k, c["pulses"], c["start"][3], c["start"][2], c["start"][0], len(X), X[:, 3].min(), X[:, 3].max(),
                 X[:, 2].min(), X[:, 2].max(), max(c["res"]), len(c["folds"]), len(c.get("also_from", []))))
        for e in c["ends"]:
            print("    end: %-20s lambda=%.4f eps=%.3e T=%.2f pulses=%d" % (e["reason"], e["x"][3], e["x"][2], e["x"][0],
                                                                      e["pulses"]))
        for l0 in c["lambda0"]:
            print("    lambda_0 = %.4f (from eps >= %.1e), dT/dlog(1/eps) = %.3f"
                  % (l0["lambda0"], l0["eps_min"], l0["slope_T_vs_log_inv_eps"]))
        for f in c["folds"]:
            print("    fold in lambda at lambda=%.4f eps=%.4g T=%.2f" % (f[3], f[2], f[0]))


if __name__ == "__main__":
    main()
