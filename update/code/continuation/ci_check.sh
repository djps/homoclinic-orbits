#!/usr/bin/env bash
# AUTO-07p checks for CI (todo task 7).  Every check runs in a temporary copy, so the repository is left clean.
#   AUTO_DIR=~/auto-07p bash update/code/continuation/ci_check.sh
# Needs: AUTO-07p built from source in $AUTO_DIR (bin/auto, lib/*.o, src/*.mod, src/homcont.f90),
# gfortran, LAPACK/BLAS (for ../shooting), python3 with numpy and scipy (for homcont).
set -euo pipefail
HERE=$(cd "$(dirname "$0")" && pwd)
CODE=$(cd "$HERE/.." && pwd)
AUTO_DIR=${AUTO_DIR:-$HOME/auto-07p}
export AUTO_DIR
WORK=$(mktemp -d)
echo "AUTO_DIR=$AUTO_DIR   work=$WORK"

fail() { echo "FAIL: $*"; exit 1; }

# labelled points in AUTO's printed output (a run log): print the "TY" field and the parameter columns
labels() { awk '$1 ~ /^-?[0-9]+$/ && NF > 6 && $3 ~ /^(EP|UZ|MX|LP|BP)$/ {print $3, $5, $6}' "$1"; }

# 1. main continuation: three-condition shooting -> mag.dat/parameters.dat -> AUTO in (eps, lambda)
echo "== 1. shooting + mag.f continuation"
make -s -C "$CODE/shooting" >/dev/null
mkdir "$WORK/main" && cd "$WORK/main"
"$CODE/shooting/run" "$CODE/shooting/example_three_conditions.nml" > shooting.log
grep -q "all three reversibility conditions hold" shooting.log || fail "three-condition shooting did not converge"
cp "$HERE/mag.f" "$HERE/c.mag.1" .
# Stop at a user point at eps = PAR(5) = 0.0820154 (not at the NMX limit, whose position depends on the step
# history and so on the machine), with room to reach it.
printf 'r = run("mag", c="mag.1", NMX=1000, UZR={5: [0.0820154]}, UZSTOP={5: [0.0820154]})\nsave(r, "main")\n' > run.auto
"$AUTO_DIR/bin/auto" run.auto > auto.log 2>&1
python3 - <<'EOF' || fail "main continuation: values at eps = 0.0820154 do not match (see auto.log)"
# UZ point at eps = 0.0820154: lambda = PAR(4), T = PAR(6).  README: AUTO gives lambda* = 0.0565473,
# T = 122.334 there (Python shooting: 0.0565473, 122.325).
uz = [l.split() for l in open("auto.log") if len(l.split()) == 12 and l.split()[2] == "UZ"]
assert uz, "no UZ point at eps = 0.0820154 (branch did not reach it)"
eps, lam, T = float(uz[0][4]), float(uz[0][10]), float(uz[0][11])
print("   at UZ: eps = %.7f  lambda = %.7f  T = %.3f   (expected 0.0820154, 0.0565473 +- 2e-6, 122.334 +- 0.02)"
      % (eps, lam, T))
assert abs(eps - 0.0820154) < 1e-7 and abs(lam - 0.0565473) < 2e-6 and abs(T - 122.334) < 0.02
EOF
echo "   ok"

# 2. enoc: run 1 of auto.mag (runs 2-4 are not defined: c.mag.2-4 never existed)
echo "== 2. enoc"
cp -r "$HERE/enoc" "$WORK/enoc"
make -s -C "$WORK/enoc" > "$WORK/enoc/make.log" 2>&1 || true
labels "$WORK/enoc/make.log" | grep -q "^UZ" || fail "enoc run 1 did not reach its UZ point"
echo "   ok: $(labels "$WORK/enoc/make.log" | tr '\n' ';')"

# 3. extensibility: all four runs
echo "== 3. extensibility"
cp -r "$HERE/extensibility" "$WORK/ext"
make -s -C "$WORK/ext" > "$WORK/ext/make.log" 2>&1 || fail "extensibility script failed (see make.log)"
[ "$(labels "$WORK/ext/make.log" | grep -c "^UZ")" -ge 3 ] || fail "extensibility runs 1-3: expected 3 UZ points"
test -s "$WORK/ext/fourth.dat" || fail "extensibility run 4: no output"
echo "   ok"

# 4. HomCont check of the straight-rod N-pulse curves (task 2)
echo "== 4. HomCont"
cp -r "$HERE/homcont" "$WORK/homcont"
make -s -C "$WORK/homcont" rod.exe > /dev/null
( cd "$WORK/homcont" && HOMCONT_CODE="$CODE" python3 homcont_check.py 0:0.02 ) | tee "$WORK/homcont/check.log"
python3 - "$WORK/homcont/homcont_results.json" <<'EOF' || fail "HomCont: disagreement with the shooting"
import json, sys
r = json.load(open(sys.argv[1]))[0]
print("max |dlambda| = %.1e, max |mu| = %.1e, points %d" % (r["max_abs_diff"], r["max_mu"], r["n_points"]))
assert r["n_points"] > 100 and r["max_abs_diff"] < 1e-5 and r["max_mu"] < 1e-12
EOF
echo "   ok"
echo "all AUTO checks passed"
