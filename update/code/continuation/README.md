# continuation (working copy of the legacy `continuation/`)

AUTO continuation of the homoclinic orbits. The original at the repository root is unchanged.

## Changes in this copy

- **`mag.f` (top level), FUNC.** Completed as the 16-dimensional system `(F, M, E3, q, X)`:
  - the quaternion equations previously overwrote the field-direction equations F(7:9), and F(14:16) were never
    set;
  - F(1) had `lambda*lambda`;
  - the O(lambda eps) force terms of the shooting model were missing.

  FUNC now agrees with the shooting right-hand side (`../shooting/postprocess.f`) to 1e-11 over a test
  integration.
- **`mag.f`, linearisation for the projection boundary conditions.** Row 7 had its entries swapped, and the
  O(lambda eps) terms were added. The end conditions `F1 = M1 = E31 = 0` are the three reversibility conditions.
- **`c.mag.1`.** `NDIM = 16`, `NBC = 17`.
- **AUTO-07p.** The scripts are Python 3 (`print(...)`). The Makefiles call `$AUTO_DIR/bin/auto <script>`
  instead of the AUTO-97 `fcon` / `f77` build. The top-level `ICND`, `FOPT` and `PVLS` have AUTO-07p signatures.

## Running (AUTO-07p in ~/auto-07p)

    export AUTO_DIR=$HOME/auto-07p
    # in a run directory: mag.f, c.mag.1, plus parameters.dat and mag.dat written by ../shooting (ncond = 3)
    $AUTO_DIR/bin/auto mag.auto

- **Amplitude condition.** `BCND` has a 19th entry, FB(18) (used when `NBC = 18`): `|U0(1:9) - rod| = PAR(10)`.
  `STPNT` sets `PAR(10)` from the first row of `mag.dat`. Without it, the start point slides along the unstable
  plane (a time-shift degeneracy) and the continuation stalls.
- **`c.mag.1`.** Continues the codimension-one orbits in `(eps, lambda)` with `T` free (`ICP = [5, 4, 6]`,
  `NTST = 300`).
- **Check.** From the shooting solution at `eps = 0.1, lambda* = 0.0516759` (`m = 1.7`), AUTO reaches
  `eps = 0.0820154` with `lambda* = 0.0565473` and `T = 122.334`. The independent Python shooting gives
  `lambda* = 0.0565473` and `T = 122.325`; the 0.009 difference in `T` is the start-amplitude convention.
- **Spurious fold.** A spurious LP is reported 2-3 steps after the start; the continuation proceeds normally after
  it.
- **`rg`.** `BCND`'s EISPACK `rg` links against AUTO-07p's `support.o` (`rg_` is exported).
