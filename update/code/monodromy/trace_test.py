import numpy as np
from theta import *
exec(open('theta_test.py').read().split("# along a trajectory")[0].replace("print(","(lambda *a,**k:None)("))
V = Ainv @ np.array([0, 1j/K]); W = V/1j
# Abel image of infinity^+ (y ~ +K mu^3): segment to a large M, then ray to infinity
M = 4*max(abs(cv.e))*np.exp(0.3j)
yM = np.sqrt(cv.y2(M)); yM = yM if abs(yM/M**3 - K) < abs(-yM/M**3 - K) else -yM
zM = Ainv @ cv.seg_integral(e0, M, y_end=yM)
u, w = np.polynomial.legendre.leggauss(400); u = 0.5*(u+1); w = 0.5*w
mu = M/u; dmu = -M/u**2
ys = np.sqrt(cv.y2(mu)); ys = np.where(abs(ys/mu**3 - K) < abs(-ys/mu**3 - K), ys, -ys)
tail = np.array([np.sum(w*(-dmu)/ys), np.sum(w*(-dmu)*mu/ys)])  # int_M^inf = int_0^1 (M/u^2)/y du
zinf = zM + Ainv @ tail
def logth(z): return np.log(theta(z, tau))
sol = solve_ivp(rhs, [0, 6], y0, rtol=1e-12, atol=1e-13, dense_output=True)
h = 1e-4
print('  s     mu1+mu2 (ODE)          i d/ds log[th(z+ - e)/th(z- - e)]     difference')
diffs = []
for s in np.linspace(0.3, 5.7, 7):
    S = sum(P[0] for P in sep_points(sol.sol(s)))
    e = lambda s: zd0 + V*s + Kc
    F = lambda s: logth(zinf - e(s)) - logth(-zinf - e(s))
    R = 1j*(F(s+h) - F(s-h))/(2*h)
    diffs.append(S - R)
    print('%5.2f  %s   %s   %s' % (s, np.round(S, 6), np.round(R, 6), np.round(S - R, 6)))
print('spread of the difference: %.1e' % np.ptp(np.abs(np.array(diffs) - np.mean(diffs))))
