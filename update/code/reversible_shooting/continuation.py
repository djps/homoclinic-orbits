"""
Small pseudo-arclength continuation driver (todo tasks 2 and 3).

Follows a curve F(x) = 0, F: R^{n+1} -> R^n, in the scaled variables y = x / scale:
  predictor  y_pred = y + ds t                 (t = unit null vector of DF, oriented along the curve)
  corrector  Newton on the bordered system  [F(x); t.(y - y_pred)] = 0
             with the Jacobian [DF diag(scale); t^T], recomputed at the predictor and reused
             (chord iterations), then once more if the chord iteration stalls.
  folds      in the parameter x[param]: sign change of det(DF without the column `param`),
             i.e. of the param component of the tangent; located by interpolation.
Step control: ds grows after easy corrections, halves after failures.

The Jacobian is by central differences; for shooting problems every column costs two flows.
"""
import numpy as np


def fd_jacobian(F, x, h):
    """Central-difference Jacobian; returns (F(x), J)."""
    f0 = np.asarray(F(x), float)
    cols = []
    for i in range(len(x)):
        e = np.zeros(len(x))
        e[i] = h[i]
        cols.append((np.asarray(F(x + e)) - np.asarray(F(x - e)))/(2*h[i]))
    return f0, np.column_stack(cols)


def null_vector(Js, t_prev=None):
    """Unit null vector of the n x (n+1) matrix Js, oriented along t_prev."""
    t = np.linalg.svd(Js)[2][-1]
    if t_prev is not None and t@t_prev < 0:
        t = -t
    return t


class Point(dict):
    """One converged point: x, tangent t (scaled), residual, det, fold flag, s."""
    __getattr__ = dict.__getitem__


def follow(F, x0, scale, param, ds=0.05, ds_min=1e-4, ds_max=0.5, nmax=200, direction=+1,
           tol=1e-10, maxit=6, fd=None, stop=None, t0=None, verbose=None):
    """Continue the solution x0 of F(x) = 0 (len(x0) = n + 1 unknowns, n equations).

    scale:  typical size of each unknown (arclength is measured in x / scale)
    param:  index of the continuation parameter used for the initial orientation and fold detection
    fd:     finite-difference steps (default 1e-6 * scale)
    stop:   callable(x) -> str or None; a non-empty string ends the run with that reason
    t0:     initial tangent in scaled variables (otherwise direction * sign of the param component)
    Returns (points, reason, folds); folds are dicts with the interpolated x and the bracketing indices.
    """
    scale = np.asarray(scale, float)
    h = 1e-6*scale if fd is None else np.asarray(fd, float)
    x = np.asarray(x0, float).copy()
    f, J = fd_jacobian(F, x, h)
    if np.max(abs(f)) > 1e3*tol:                        # polish the start at fixed parameter
        x = _newton_fixed(F, x, param, h, tol, maxit)
        f, J = fd_jacobian(F, x, h)
    Js = J*scale
    t = null_vector(Js, t0)
    if t0 is None and np.sign(t[param]) != np.sign(direction):
        t = -t
    pts = [Point(x=x.copy(), t=t, res=float(np.max(abs(f))), det=_det(J, param), fold=False, s=0.0)]
    folds, s, reason = [], 0.0, "nmax"
    if verbose:
        verbose(pts[-1])
    while len(pts) < nmax:
        y = x/scale
        ok = False
        while not ok:
            yp = y + ds*t
            ok, xn, it = _corrector(F, yp, t, scale, h, tol, maxit)
            if not ok:
                ds *= 0.5
                if ds < ds_min:
                    return pts, "step size below ds_min", folds
        f, J = fd_jacobian(F, xn, h)
        tn = null_vector(J*scale, t)
        if tn@t < 0.5:                                  # tangent turned too far: likely branch jumping
            ds *= 0.5
            if ds < ds_min:
                return pts, "tangent jump", folds
            continue
        s += ds
        d = _det(J, param)
        fold = np.sign(tn[param]) != np.sign(t[param])
        pts.append(Point(x=xn.copy(), t=tn, res=float(np.max(abs(f))), det=d, fold=bool(fold), s=s))
        if fold:
            folds.append(dict(i=len(pts) - 2, x=list(_hermite_fold(x/scale, t, xn/scale, tn, ds, param)*scale)))
        if verbose:
            verbose(pts[-1])
        x, t = xn, tn
        ds = min(ds*1.5, ds_max) if it <= 3 else (ds if it <= 5 else ds*0.7)
        if stop is not None:
            r = stop(x)
            if r:
                reason = r
                break
    return pts, reason, folds


def _hermite_fold(y0, t0, y1, t1, ds, param):
    """Cubic Hermite interpolant through (y0, t0), (y1, t1) over arclength ds; returns it at the
    extremum of its param component (the fold), found on a fine grid."""
    u = np.linspace(0, 1, 2001)[:, None]
    h00, h10, h01, h11 = 2*u**3 - 3*u**2 + 1, u**3 - 2*u**2 + u, -2*u**3 + 3*u**2, u**3 - u**2
    Y = h00*y0 + h10*ds*t0 + h01*y1 + h11*ds*t1
    k = np.argmax(Y[:, param]) if t0[param] > 0 else np.argmin(Y[:, param])
    return Y[k]


def _det(J, param):
    return float(np.linalg.det(np.delete(J, param, axis=1)))


def _corrector(F, yp, t, scale, h, tol, maxit):
    """Newton (chord) iteration on [F(x); t.(y - yp)] = 0 starting from the predictor."""
    y = yp.copy()
    for attempt in range(2):
        f, J = fd_jacobian(F, y*scale, h)
        A = np.vstack([J*scale, t])
        try:
            lu = np.linalg.inv(A)
        except np.linalg.LinAlgError:
            return False, None, maxit
        for it in range(1, maxit + 1):
            dy = lu@np.r_[f, t@(y - yp)]
            y = y - dy
            f = np.asarray(F(y*scale), float)
            if not np.all(np.isfinite(f)):
                return False, None, maxit
            if np.max(abs(f)) < tol and np.max(abs(dy)) < 1e-5:
                return True, y*scale, it + 2*attempt
        # chord stalled: one more round with a fresh Jacobian
    return False, None, maxit


def _newton_fixed(F, x, param, h, tol, maxit):
    """Newton at fixed x[param] (to polish a starting point)."""
    x = x.copy()
    for _ in range(3*maxit):
        f, J = fd_jacobian(F, x, h)
        if np.max(abs(f)) < tol:
            break
        dx = np.linalg.solve(np.delete(J, param, axis=1), f)
        x[np.arange(len(x)) != param] -= dx
    return x
