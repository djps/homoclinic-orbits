#!/usr/bin/env python3
"""AUTO BVP check of the helix homoclinic families of task 3 (todo task 6).

For each family of ../../data/helix_fold_eps<eps>.json (Python continuation in the helix amplitude w1):
  1. seed: the Python orbit at w1 = 0.1 is re-solved with reversible_shooting.Shooter and the half orbit,
     from the helix to Fix(R_a), is written to seed.dat (time scaled to [0, 1]); parameters to seed.par;
  2. AUTO (helix.exe, c.helix) continues it in w1 with (delta, T, a) free, downwards through the fold
     (LP) and back up to w1 = 0.1 on the partner branch, or until NMX;
  3. check: at 10 points of the AUTO branch the Python shooting (independent integrator) is re-solved at
     AUTO's w1, starting from AUTO's (delta, T, a), and the differences are reported; the AUTO folds are
     compared with the Python folds, and the pulses of the orbit at the end of the branch are counted.
Results: helix_results.json.

Usage: python3 helix_check.py [eps] [family ...]      (default eps 0.05, all families in the file)
"""
import json, os, subprocess, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CODE = os.environ.get("HELIX_CODE", os.path.join(HERE, "..", ".."))   # update/code (set when run from a copy)
sys.path.insert(0, os.path.join(CODE, "reversible_shooting"))
import reversible_shooting as R

AUTO_DIR = os.environ.get("AUTO_DIR", os.path.expanduser("~/auto-07p"))
ROD0 = (1.0, 1.0, 0.3)
D0 = 1e-6
LP, UZ, EP, MX = 5, -4, 9, -9          # AUTO type codes for BVPs in the b-file


def shooter(eps, w1):
    rod = R.Rod(eps)
    yh, c = R.relative_equilibrium(rod, R.small_helix(*ROD0, w1))
    return R.Shooter(rod, yh, c, d0=D0, phase_ref=3)


def seed(fam, eps, n=3000):
    delta, T, a, w1 = fam["x"][0]
    S = shooter(eps, w1)
    z, res, sv = S.solve([delta, T, a])
    delta, T, a = z
    Y = S.rod.flow(S.start(delta), T, dense_output=True).sol(np.linspace(0, T, n + 1)).T
    np.savetxt(os.path.join(HERE, "seed.dat"), np.column_stack([np.linspace(0, 1, n + 1), Y]), fmt="%.15e")
    with open(os.path.join(HERE, "seed.par"), "w") as f:
        f.write(" ".join("%.15e" % v for v in [eps, w1, delta, T, a, D0, *ROD0, 2.0]) + "\n")
    return dict(eps=eps, w1=w1, delta=delta, T=T, a=a, res=float(res), sigma_min=float(sv[-1]))


def run_auto():
    for f in ("b.helix", "s.helix", "d.helix"):        # never read a previous run's output
        if os.path.exists(os.path.join(HERE, f)):
            os.remove(os.path.join(HERE, f))
    open(os.path.join(HERE, "run_helix.auto"), "w").write('r = run("helix", c="helix")\nsave(r, "helix")\n')
    subprocess.run([os.path.join(AUTO_DIR, "bin", "auto"), "run_helix.auto"], cwd=HERE, check=True,
                   stdout=subprocess.DEVNULL, env=dict(os.environ, AUTO_DIR=AUTO_DIR))
    rows, names = [], None
    for line in open(os.path.join(HERE, "b.helix")):
        w = line.split()
        if w[:2] == ["0", "PT"]:
            names = w[4:]
        elif names and len(w) == len(names) + 4 and w[0] != "0":
            rows.append(dict(TY=int(w[2]), **{k: float(v) for k, v in zip(names, w[4:])}))
    return rows


def main():
    args = sys.argv[1:]
    eps = float(args.pop(0)) if args and args[0][0].isdigit() else 0.05
    fams = json.load(open(os.path.join(CODE, "data", "helix_fold_eps%g.json" % eps)))
    if args:
        fams = [f for f in fams if f["name"] in args]
    results = []
    for fam in fams:
        sd = seed(fam, eps)
        B = run_auto()
        lps = [b for b in B if b["TY"] == LP]
        end = B[-1]
        # Python check at AUTO points: re-solve the shooting at AUTO's w1 from AUTO's (delta, T, a)
        sel = [B[i] for i in np.linspace(0, len(B) - 1, 10).astype(int)]
        chk = []
        for b in sel:
            S = shooter(eps, b["PAR(2)"])
            zA = np.array([b["PAR(3)"], b["PAR(4)"], b["PAR(5)"]])
            z, res, sv = S.solve(zA)
            chk.append(dict(w1=b["PAR(2)"], auto=zA.tolist(), python=z.tolist(), diff=float(abs(z - zA).max()),
                            python_residual=float(res), sigma_min=float(sv[-1])))
        bend = B[-1]
        end_pulses = R.count_pulses(shooter(eps, bend["PAR(2)"]), [bend["PAR(3)"], bend["PAR(4)"], bend["PAR(5)"]])
        py_folds = [f["w1"] for f in fam.get("folds", [])]
        print("%-10s seed w1 %.3f T %.3f | AUTO %d points, end %s at w1 %.5f T %.3f | LP w1 %s (amp %s) | "
              "Python folds w1 %s | end pulses %s | max |AUTO - Python| %.1e"
              % (fam["name"], sd["w1"], sd["T"], len(B), {LP: "LP", UZ: "UZ", EP: "EP", MX: "MX"}.get(end["TY"], end["TY"]),
                 end["PAR(2)"], end["PAR(4)"], ["%.5f" % b["PAR(2)"] for b in lps],
                 ["%.5f" % b["PAR(11)"] for b in lps], ["%.5f" % w for w in py_folds],
                 end_pulses, max(c["diff"] for c in chk)), flush=True)
        results.append(dict(name=fam["name"], eps=eps, seed=sd, n_points=len(B), end_type=end["TY"],
                            end=end, folds_auto=[dict(w1=b["PAR(2)"], amp=b["PAR(11)"], T=b["PAR(4)"]) for b in lps],
                            folds_python=fam.get("folds", []), python_reason=fam.get("reason"), check=chk,
                            end_pulses=end_pulses, max_abs_diff=max(c["diff"] for c in chk),
                            branch=[[b["PAR(2)"], b["PAR(3)"], b["PAR(4)"], b["PAR(5)"], b["PAR(11)"]] for b in B]))
    json.dump(results, open(os.path.join(HERE, "helix_results.json"), "w"), indent=1)


if __name__ == "__main__":
    main()
