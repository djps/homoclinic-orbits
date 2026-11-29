import numpy as np
exec(open('dirac.py').read().split("for trial")[0])
res = dict(cas_dirac=0, cas_ht_E=1e9, img=0, coef=[])
for t in range(6):
    nu = rng.uniform(0.3,1.5)*rng.choice([1,-1]); mt, nt = rng.normal(size=3), rng.normal(size=3)
    y = np.concatenate([mt-K*nu*e3, nt-nu*mt, -nu*nt]); P = Pi(y); D = dphi(nu); C = D@P@D.T
    PD = P - P@D.T@np.linalg.pinv(C)@D@P
    dPsiT = np.zeros((9,6)); dPsiT[0:3,0:3] = np.eye(3); dPsiT[6:9,3:6] = -np.eye(3)/nu
    PDc = dPsiT.T@PD@dPsiT; HT = heavy_top(mt, nt)
    gE = np.r_[mt/K, 0,0,1.]; gN = np.r_[0,0,0, nt]; gMN = np.r_[nt, mt]; gm3 = np.r_[e3, 0,0,0]
    Xg = HT@np.r_[mt/nu + K*e3, 0,0, K/nu]                       # gauge direction
    perp = lambda v: v - (v@Xg)/(Xg@Xg)*Xg
    # Dirac: |nt|^2, mt.nt, E are Casimirs modulo the gauge direction
    res['cas_dirac'] = max(res['cas_dirac'], *(np.linalg.norm(perp(PDc@g)) for g in (gE,gN,gMN)))
    # heavy top: E is NOT a Casimir modulo gauge
    res['cas_ht_E'] = min(res['cas_ht_E'], np.linalg.norm(perp(HT@gE)))
    Ann = np.linalg.svd(Xg.reshape(1,-1))[2][1:]
    Dred = Ann@(PDc-HT)@Ann.T
    # image of the rank-2 difference vs. the twist field X_m3 and the field X_E
    U,S,Vt = np.linalg.svd(Dred); img = U[:,:2]
    a = Ann@(HT@gm3); r = a - img@(img.T@a)
    res['img'] = max(res['img'], np.linalg.norm(r)/np.linalg.norm(a))
    # Dirac (reduced) vs heavy top (reduced): the Dirac bracket is HT minus the part that moves E:
    # candidate:  Pi_D = Pi_HT - X_m3 ^ Y  with Y chosen so that E becomes a Casimir.
print({k:('%.1e'%v if not isinstance(v,list) else v) for k,v in res.items()})
