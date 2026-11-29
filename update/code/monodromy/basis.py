import numpy as np
from fractions import Fraction
from math import lcm
from flows import *

def hnf2(rows):
    """Row HNF of integer 2-vectors -> basis (2 rows)."""
    rows = [list(map(int, r)) for r in rows if any(r)]
    # column 0 gcd
    def egcd(a, b):
        if b == 0: return (a, 1, 0)
        g, x, y = egcd(b, a % b); return (g, y, x - (a//b)*y)
    while sum(1 for r in rows if r[0] != 0) > 1:
        rows.sort(key=lambda r: (r[0] == 0, abs(r[0])))
        p = rows[0]
        for k in range(1, len(rows)):
            if rows[k][0]:
                q = rows[k][0]//p[0]
                rows[k] = [rows[k][0]-q*p[0], rows[k][1]-q*p[1]]
    rows.sort(key=lambda r: (r[0] == 0, abs(r[0])))
    first = rows[0]
    rest = [r[1] for r in rows[1:] if r[1] != 0]
    g = 0
    for v in rest: g = np.gcd(g, abs(v))
    return [first, [0, g]]

def angle_to(z, x):
    a = sum(z[3*k]*x[3*k] + z[3*k+1]*x[3*k+1] for k in range(3))
    b = sum(z[3*k+1]*x[3*k] - z[3*k]*x[3*k+1] for k in range(3))
    return -np.arctan2(b, a)

def basis_from(x, vecs, maxden=60):
    A, B = None, None
    for i in range(len(vecs)):
        for j in range(i+1, len(vecs)):
            if abs(vecs[i][0]*vecs[j][1]-vecs[i][1]*vecs[j][0]) > 1e-3:
                A, B = vecs[i], vecs[j]; break
        if A is not None: break
    M = np.array([A[:2], B[:2]]).T
    co = [np.linalg.solve(M, v[:2]) for v in vecs]
    fr = [(Fraction(c[0]).limit_denominator(maxden), Fraction(c[1]).limit_denominator(maxden)) for c in co]
    err = max(max(abs(float(f[0])-c[0]), abs(float(f[1])-c[1])) for f, c in zip(fr, co))
    D = 1
    for f in fr: D = lcm(D, f[0].denominator, f[1].denominator)
    H = hnf2([[int(f[0]*D), int(f[1]*D)] for f in fr])
    # Gauss reduction of the integer basis, measured in the (T, s) plane
    P = lambda h: (h[0]*A[:2] + h[1]*B[:2])/D
    h1, h2 = H
    for _ in range(200):
        if np.linalg.norm(P(h2)) < np.linalg.norm(P(h1)): h1, h2 = h2, h1
        mu = round(np.dot(P(h1), P(h2))/np.dot(P(h1), P(h1)))
        if mu == 0: break
        h2 = [h2[0]-mu*h1[0], h2[1]-mu*h1[1]]
    H = [h1, h2]
    out = []
    for h in H:
        TS = (h[0]*A[:2] + h[1]*B[:2])/D
        z = flow(XI2, flow(XH, x, TS[0]), TS[1])
        th = angle_to(z, x)
        th = min([th, -th], key=lambda t: np.linalg.norm(rot(z, t) - x))
        v, res = refine(x, [TS[0], TS[1], th])
        out.append((v, res))
    return out, err, D
