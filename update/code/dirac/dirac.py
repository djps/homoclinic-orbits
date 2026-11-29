import numpy as np

rng = np.random.default_rng(0)

K = 1.3

def hat(v): return np.array([[0,-v[2],v[1]],[v[2],0,-v[0]],[-v[1],v[0],0]])
  
def Pi(y):
    """ambient bivector: {f,g} = grad f^T Pi grad g, Pi = -J (synthesis: {m_i,m_j}=-eps m_k)."""
    m,n,B = y[:3],y[3:6],y[6:]
    Z = np.zeros((3,3))
    J = np.block([[hat(m),hat(n),hat(B)],[hat(n),hat(B),Z],[hat(B),Z,Z]])
    return -J
  
def dphi(nu):
    """gradients of phi = Gamma(nu) = K nu e3 + m + n/nu + B/nu^2 (3 x 9)."""
    I = np.eye(3); return np.hstack([I, I/nu, I/nu**2])
  
def heavy_top(mt, nt):
    Z = np.zeros((3,3)); return -np.block([[hat(mt),hat(nt)],[hat(nt),Z]])
e3 = np.array([0,0,1.])

for trial in range(4):
    nu = rng.uniform(-1.5,-0.3) if trial%2 else rng.uniform(0.3,1.5)
    mt, nt = rng.normal(size=3), rng.normal(size=3)
    y = np.concatenate([mt - K*nu*e3, nt - nu*mt, -nu*nt])          # point of M_nu
    G = K*nu*e3 + y[:3] + y[3:6]/nu + y[6:]/nu**2
    P = Pi(y); D = dphi(nu)
    C = D@P@D.T
    Gp = (K*nu**2*e3 + nu*mt + nt)/nu**2                          # d/dmu Gamma at nu on M
    # first-class combination and its Hamiltonian field
    Xpsi = P@(D.T@Gp)
    tangent = np.abs(D@Xpsi).max()
    # Dirac bivector w.r.t. the second-class part (pseudo-inverse of C)
    PD = P - P@D.T@np.linalg.pinv(C)@D@P
    # coordinates on M: chart (mt, nt) -> y ; dPsi: ambient covector from (mt,nt) covector
    #   mt = m + K nu e3,  nt = -B/nu
    dPsiT = np.zeros((9,6)); dPsiT[0:3,0:3] = np.eye(3); dPsiT[6:9,3:6] = -np.eye(3)/nu
    PDc = dPsiT.T@PD@dPsiT                     # Dirac bivector in (mt, nt) components
    HT = heavy_top(mt, nt)
    AF = HT.copy(); AF[0,1] += K*nu; AF[1,0] -= K*nu    # heavy top + constant cocycle
    # gauge direction in chart coordinates: X_psi pushed forward
    xg = np.concatenate([Xpsi[0:3], -Xpsi[6:9]/nu])
    pred = np.concatenate([K*np.cross(mt,e3)+K/nu*np.cross(nt,e3), K*np.cross(nt,e3)+np.cross(nt,mt)/nu])
    # annihilator of the gauge direction (5 covectors)
    U,S,Vt = np.linalg.svd(xg.reshape(1,-1)); Ann = Vt[1:]
    red = lambda Q: Ann@Q@Ann.T
    print('nu=%+.3f rank C=%d |sv|=%s  X_psi tangent:%.1e |X_psi|=%.3f  X_psi = predicted:%.1e'
          % (nu, np.linalg.matrix_rank(C,1e-9), np.round(np.linalg.svd(C,compute_uv=False),4), tangent, np.linalg.norm(Xpsi), np.linalg.norm(xg-pred)))
    print('   on gauge-invariant covectors: |Dirac - heavy top| = %.2e,  |Dirac - (heavy top + cocycle)| = %.2e,  |heavy top - cocycle version| = %.2e'
          % (np.abs(red(PDc)-red(HT)).max(), np.abs(red(PDc)-red(AF)).max(), np.abs(red(HT)-red(AF)).max()))
    print('   full 6x6: |Dirac - heavy top| = %.2e' % np.abs(PDc-HT).max())
