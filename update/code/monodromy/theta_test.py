import numpy as np, itertools
from theta import *
y0 = np.array([0.4,-0.2,1.0, 0.51,0.85,1.36, 0.3,0.5,0.8])
cv = Curve(Pcoef(y0)); sym, Aper, Bper, tau = riemann_matrix(cv)
Ainv = np.linalg.inv(Aper)
e0 = cv.e[0]
def z_of(P):
    mu, y = P
    return Ainv @ cv.seg_integral(e0, mu, y_end=y)
def zD(y):
    return sum(z_of(P) for P in sep_points(y))
half = [np.array(a)/2 + tau@np.array(b)/2 for a in itertools.product([0,1],repeat=2) for b in itertools.product([0,1],repeat=2)]
# Riemann constant: the half period for which theta(z(P)-zD-Kc) vanishes at both P_j
D0 = sep_points(y0); zd0 = zD(y0)
rng = np.random.default_rng(3)
def randP():
    mu = complex(rng.normal(), rng.normal()); y = np.sqrt(cv.y2(mu))*rng.choice([1,-1]); return (mu, y)
scores = []
for h in half:
    v = [abs(theta(z_of(P) - zd0 - h, tau)) for P in D0]
    r = np.median([abs(theta(z_of(randP()) - zd0 - h, tau)) for _ in range(6)])
    scores.append((max(v)/r, h))
scores.sort(key=lambda t: t[0])
Kc = scores[0][1]
print('Riemann constant: ratio %.1e (next best %.1e)' % (scores[0][0], scores[1][0]))
# along a trajectory: zD(s) linear with velocity V = A^{-1}(0, i/K)?
V = Ainv @ np.array([0, 1j/K])
sol = solve_ivp(rhs, [0, 6], y0, rtol=1e-12, atol=1e-13, dense_output=True)
print(' s    |zD(s)-zD(0)-Vs| mod lattice   |theta at P1|,|theta at P2|  / typical')
def modlat(d):
    # reduce d modulo Z^2 + tau Z^2
    M = np.column_stack([np.eye(2), tau]).astype(complex)
    R = np.vstack([np.column_stack([np.eye(2), tau.real]), np.column_stack([np.zeros((2,2)), tau.imag])])
    x = np.linalg.solve(R, np.concatenate([d.real, d.imag]))
    x -= np.round(x)
    return R @ x
for s in [0.5, 1.5, 3.0, 4.5, 6.0]:
    y = sol.sol(s); Ps = sep_points(y)
    d = zD(y) - zd0 - V*s
    th = [abs(theta(z_of(P) - zd0 - V*s - Kc, tau)) for P in Ps]
    typ = np.median([abs(theta(z_of(randP()) - zd0 - V*s - Kc, tau)) for _ in range(6)])
    print('%4.1f   %.1e      %.1e %.1e  / %.2f' % (s, np.linalg.norm(modlat(d)), th[0], th[1], typ))
np.save('theta_setup.npy', dict(tau=tau, Aper=Aper, Kc=Kc, V=V, zd0=zd0), allow_pickle=True)
