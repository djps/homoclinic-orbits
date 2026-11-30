"""
Continue the primary pair of helix homoclinic orbits (A, B) in the helix amplitude at
fixed eps, down to the fold where they annihilate.  Usage: python3 helix_amplitude.py eps
Output: data/comp1_eps<eps>.json
"""

import numpy as np, sys, json, reversible_shooting as R

eps = float(sys.argv[1])
rod0 = np.array([0, 0, 1, 0, 0, 1, 0, 0, 0.3])

def setup(e, w1, ref=3):
    rod = R.Rod(e)
    yh, c = R.relative_equilibrium(rod, R.small_helix(1, 1, 0.3, w1))
    return R.Shooter(rod, yh, c, phase_ref=ref)

# primaries at eps=0.05, amplitude 0.1; continue in eps first if needed
starts = {"A": [0.57958, 19.9660, 1.6194], "B": [3.42959, 19.9721, 1.9013]}
out = {}
for name, z in starts.items():
    z = list(z)
    z[0] += np.angle(setup(0.05, 0.1, None).v[3])   # convert to normalised phase
    if eps != 0.05:
        for e in np.linspace(0.05, eps, 6)[1:]:
            z, r, sv = setup(e, 0.1).solve(z)
            if r > 1e-8:
                print(name, "eps continuation failed at", e, r, flush=True)
                break
    rows = []
    w = 0.1
    zp = None
    while w > 1e-4:
        S = setup(eps, w)
        amp = R.orbit_distance(S.yh, rod0)
        guess = z if zp is None else list(np.array(z) + (np.array(z) - np.array(zp))*0.5)
        try:
            z2, r, sv = S.solve(guess)
            if r > 1e-8:
                z2, r, sv = S.solve(z)
        except Exception as ex:
            r = 1.0
        if r > 1e-8 or abs(z2[1] - z[1]) > 3 or abs(np.angle(np.exp(1j*(z2[0] - z[0])))) > 0.6:
            print(name, "eps=%g lost at w=%.5f (amp %.2e), res %.1e" % (eps, w, amp, r), flush=True)
            break
        rows.append([w, amp, *z2, r, sv[-1]])
        print(name, "eps=%g w=%.5f amp=%.3e delta=%.5f T=%.4f a=%.4f res=%.1e svmin=%.4f" % (eps, w, amp, *z2, r, sv[-1]), flush=True)
        zp, z = z, list(z2)
        w *= 0.8 if sv[-1] > 0.01 else 0.95
    out[name] = rows
json.dump(out, open("../data/comp1_eps%g.json" % eps, "w"))
