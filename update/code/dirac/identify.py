import numpy as np
exec(open('dirac.py').read().split("for trial")[0])
out=[]
for t in range(6):
    nu = rng.uniform(0.3,1.5)*rng.choice([1,-1]); mt, nt = rng.normal(size=3), rng.normal(size=3)
    y = np.concatenate([mt-K*nu*e3, nt-nu*mt, -nu*nt]); P = Pi(y); D = dphi(nu); C = D@P@D.T
    PD = P - P@D.T@np.linalg.pinv(C)@D@P
    dPsiT = np.zeros((9,6)); dPsiT[0:3,0:3] = np.eye(3); dPsiT[6:9,3:6] = -np.eye(3)/nu
    PDc = dPsiT.T@PD@dPsiT; HT = heavy_top(mt, nt)
    Xg = HT@np.r_[mt/nu + K*e3, 0,0, K/nu]; Ann = np.linalg.svd(Xg.reshape(1,-1))[2][1:]
    Dred = Ann@(PDc-HT)@Ann.T
    G = {'m3':np.r_[e3,0,0,0], 'E':np.r_[mt/K,0,0,1.], '|m|^2/2':np.r_[mt,0,0,0], 'n3':np.r_[0,0,0,e3],
         '|n|^2/2':np.r_[0,0,0,nt], 'm.n':np.r_[nt,mt], 'n.(m x e3)':np.r_[np.cross(e3,nt), np.cross(mt,e3)]}
    X = {k: Ann@(HT@g) for k,g in G.items()}
    # Dirac formula for removing the pair (E, f):  -(X_E X_f^T - X_f X_E^T)/{E,f}
    for f in ['n.(m x e3)','m.n','|m|^2/2','n3']:
        Ef = G['E']@HT@G[f]
        if abs(Ef) < 1e-9: continue
        cand = -(np.outer(X['E'],X[f]) - np.outer(X[f],X['E']))/Ef
        out.append((f, np.abs(Dred-cand).max()/np.abs(Dred).max()))
import collections
d=collections.defaultdict(list)
for f,e in out: d[f].append(e)
for f,v in d.items(): print('remove pair (E, %s): relative mismatch max %.1e' % (f, max(v)))
