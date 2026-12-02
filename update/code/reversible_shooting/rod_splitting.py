#!/usr/bin/env python3
"""
First-order splitting of the straight rod's primary homoclinic orbit (todo task 4, splitting prefactor).

Rod (1, 1, lambda), perturbation Rod(eps).  The two-condition solution (T, a) (delta = 0) leaves the third
reversibility condition g = B.u_a; to first order g = eps g1 with
    g1 = int_{-inf}^{T0} F(s) ds = (1/2) int_R F(s) ds,   F = w . X_H1(gamma0),
where gamma0 is the eps = 0 homoclinic orbit, X_H1 = d(rhs)/d eps, and w solves the adjoint equation
w' = -DX(gamma0)^T w with w(T0) = grad G3 - [dG3/d(T,a)] [dG12/d(T,a)]^{-1} grad G12  (elimination of T, a).
F is even about T0 (reversibility).

Complex time: gamma0 and w are continued along paths in t = s - T0; the integrand has a pole at
t1 = i pi/(2 kappa) (double pole in y).  Residues by circular contours, checked with a rectangle contour
0 < Im t < pi/kappa against the real-line integral.

Usage: python3 rod_splitting.py [lambda]     (about 3 min)
"""
import sys
import numpy as np
import reversible_shooting as R
from scipy.integrate import solve_ivp
from rod_multipulse import two, S_, rod0
rod=R.Rod(0.0)
D=np.diag([1.0,1.0,1/R.K3]); E3x=np.array([[0,-1,0],[1,0,0],[0,0,0.0]])
def X(a): return np.array([[0,-a[2],a[1]],[a[2],0,-a[0]],[-a[1],a[0],0]])
def J(y):
    m,n,B=y[:3],y[3:6],y[6:]; u=D@m; Z=np.zeros((3,3),dtype=y.dtype)
    return np.block([[X(m)@D-X(u), -E3x, Z],[X(n)@D, -X(u), -E3x],[X(B)@D, Z, -X(u)]])
def XH1(y):
    n,B=y[3:6],y[6:]; h=np.array([2*n[0],2*n[1],n[2]]); return np.r_[np.cross(n,h),np.cross(B,h),0,0,0]
def F_(z): return z[9:18]@XH1(z[:9])
def rhs_aug(y,w): return np.r_[rod.rhs(0,y), -J(y).T@w, w@XH1(y)]
def path(z, t0, t1, rtol=1e-11):
    d=t1-t0
    blow=lambda u,zz: 1e4-np.linalg.norm(zz[:9]); blow.terminal=True
    s=solve_ivp(lambda u,zz: d*rhs_aug(zz[:9],zz[9:18]),[0,1],z,method="DOP853",rtol=rtol,atol=1e-14,events=blow)
    return s.y[:,-1]
def setup(lam,T=None,a=None):
    T=T or 19.26; a=a if a is not None else -0.29
    (T0,a0),G,r=two(0.0,T,a,lam)
    S=S_(0.0,lam); y0=S.start(0.0)
    p=rod.flow(y0,T0).y[:,-1]
    def Gy(y,aa):
        uu=np.array([np.cos(aa),np.sin(aa)]); return np.array([y[0:2]@uu,y[3:5]@uu,y[6:8]@uu])
    DGy=R.jac(lambda y: Gy(y,a0),p)
    dGda=(Gy(p,a0+1e-6)-Gy(p,a0-1e-6))/2e-6
    A=np.column_stack([DGy@rod.rhs(0,p),dGda])
    c=DGy[2]-A[2]@np.linalg.inv(A[:2])@DGy[:2]
    ev=np.linalg.eigvals(J(rod0(lam)))
    kap=max(ev.real); Om=abs(ev[np.argmax(ev.real)].imag)
    return T0,a0,p,c,kap,Om


def main(lam=0.3):
    T0, a0, p, c, kap, Om = setup(lam)
    z0 = np.r_[p, c, 0].astype(complex)
    def _w(pts, z):
        for a, b in zip(pts[:-1], pts[1:]):
            z = path(z, a, b)
        return z
    zr, zl = _w([0j, 22 + 0j], z0), _w([0j, -22 + 0j], z0)
    g1 = (zr[18] - zl[18]).real/2
    (Ts, as_), G, r = two(1e-5, T0, a0, lam)
    print("lambda=%.3f kappa=%.4f Omega=%.4f T0=%.4f a0=%.4f" % (lam, kap, Om, T0, a0))
    print("g1 from the adjoint integral %.6f, from g/eps at eps=1e-5 %.6f" % (g1, G[2]/1e-5))
    t1 = np.pi/(2*kap)
    for rr in (0.3, 0.6):
        z = _w([0j, 1j*(t1 - rr)], z0)
        I0 = z[18]
        z = _w([1j*t1 - 1j*rr*np.exp(1j*th) for th in np.linspace(0, 2*np.pi, 65)], z)
        print("residue at t1 = %.4fi (r=%.1f): %s" % (t1, rr, (z[18] - I0)/(2j*np.pi)))
    res0 = (z[18] - I0)/(2j*np.pi)
    z = _w([0j, 22 + 0j, 22 + 1j*np.pi/kap, -22 + 1j*np.pi/kap, -22 + 0j, 0j], z0)
    print("rectangle 0 < Im t < pi/kappa, /(2 pi i): %s" % (z[18]/(2j*np.pi)))
    print("single-pole estimate pi i Res = %.6f vs g1 = %.6f; shifted-line remainder %.6f"
          % ((1j*np.pi*res0).real, g1, g1 - (1j*np.pi*res0).real))


if __name__ == "__main__":
    main(float(sys.argv[1]) if len(sys.argv) > 1 else 0.3)
