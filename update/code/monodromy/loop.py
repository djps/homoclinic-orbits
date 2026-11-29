import numpy as np
from flows import *

def helix(p, r, w):
    w = np.asarray(w, float)
    y = np.concatenate([w - 2*K*p*E3, K*r*E3 - 2*p*w, r*w])
    return y, AL*y[2] - 2*p

P_, R_, W_ = -0.3, 0.8, [0.3, 0, 0.9]
yh, c = helix(P_, R_, W_)
g = lambda y: XH(y) - c*Xm3(y)
Jg = np.column_stack([(g(yh+1e-7*e)-g(yh-1e-7*e))/2e-7 for e in np.eye(9)])
lam, V = np.linalg.eig(Jg)
iu = [i for i in range(9) if lam[i].real > 1e-3 and lam[i].imag > 0][0]
is_ = [i for i in range(9) if lam[i].real < -1e-3 and lam[i].imag > 0][0]
vu, vs = V[:, iu], V[:, is_]

def loop_point(phi, eps):
    return yh + eps*((vu).real/np.linalg.norm(vu) + (np.exp(1j*phi)*vs).real/np.linalg.norm(vs))

C0 = casimirs(yh)
def gradC(y):
    m, n, B = y[:3], y[3:6], y[6:]
    return np.array([np.concatenate([B, n, m]), np.concatenate([0*m, B, n]),
                     np.concatenate([0*m, 0*n, 2*B])])

def to_leaf(x):
    for _ in range(20):
        r = casimirs(x) - C0
        if np.abs(r).max() < 1e-15: break
        G = gradC(x)
        x = x - G.T @ np.linalg.solve(G @ G.T, r)
    return x

def loop_point(phi, eps):
    x = yh + eps*((vu).real/np.linalg.norm(vu) + (np.exp(1j*phi)*vs).real/np.linalg.norm(vs))
    return to_leaf(x)
