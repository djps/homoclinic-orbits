import numpy as np
K, K3 = 1.0, 0.75
E3 = np.array([0,0,1.])
def helix(p, r, w):
    w = np.asarray(w, float)
    return np.concatenate([w - 2*K*p*E3, K*r*E3 - 2*p*w, r*w])
def casimirs(y):
    m,n,B = y[:3],y[3:6],y[6:]; return np.array([0.5*n@n + m@B, B@n, B@B])
def F(y):
    m,n,B = y[:3],y[3:6],y[6:]; u = m/K + (1/K3-1/K)*m[2]*E3
    return np.array([0.5*m@u + n[2], m[2], n@m + K*B[2]])
def Pcoef_from(Fv, C):
    H, m3, I2 = Fv; a4 = 2*K*H + (1-K/K3)*m3**2
    return np.array([K**2, 2*K*m3, a4, 2*I2, 2*C[0], 2*C[1], C[2]])
yh = helix(-0.3, 0.8, [0.3, 0, 0.9]); C = casimirs(yh)
def straight_rods(C):
    out = []
    for B3 in (np.sqrt(C[2]), -np.sqrt(C[2])):
        n3 = C[1]/B3; m3 = (C[0] - 0.5*n3**2)/B3
        out.append(np.array([0,0,m3, 0,0,n3, 0,0,B3]))
    return out
def Delta(m3,n3,B3): return m3**2*n3**2-4*K*n3**3-4*m3**3*B3-27*K**2*B3**2+18*K*m3*n3*B3
