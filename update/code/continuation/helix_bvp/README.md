# Helix homoclinic orbits as an AUTO boundary value problem

This is an independent check of todo task 3: the 1-, 3-, 5- and 7-pulse helix homoclinic families, continued in
the helix amplitude `w1`.

HomCont can't do this. The orbit leaves the helix `y_h` and returns to a rotated copy of it, so its end point lies
on a circle of equilibria and is not isolated. Reversibility gets round this. The half orbit from `y_h` to
`Fix(R_a)` is computed, and its mirror image under `R_a` closes it on the twist orbit of `y_h`. This is the
formulation of `reversible_shooting.Shooter`, written as a plain BVP (`IPS = 4`) in `helix.f90`:

```
u' = T f(u),   t in [0, 1]                       Rod(eps): 1/J = 2 eps, 1/K_a = eps
u(0) = y_h + d0 Re(e^{i delta} v)                9 conditions, d0 = 1e-6
m(1).u_a = n(1).u_a = B(1).u_a = 0               3 conditions: u(1) in Fix(R_a), u_a = (cos a, sin a, 0)
```

With `NBC = 12` there are 4 free parameters, `ICP = [2, 3, 4, 5]`: `(w1, delta, T, a)`. Folds in `w1` are
AUTO LP points.

`BCND` recomputes the helix and its eigenvector at every call, so `w1` and `eps` can vary:

- `y_h` and its rate `c`: Gauss-Newton for the relative equilibrium at fixed Casimirs and `m3`, from
  `small_helix(1, 1, 0.3, w1)`;
- the leading unstable eigenvector `v` of `X_H - c X_m3`: LAPACK, scaled to norm 1 with component 4 real and
  positive.

All three are computed as in Python (`phase_ref = 3`), so `delta` is the Python `delta`.

Parameters:

| | |
|---|---|
| `PAR(1)` | `eps` |
| `PAR(2)` | `w1` |
| `PAR(3)` | `delta` |
| `PAR(4)` | `T` (half orbit) |
| `PAR(5)` | `a` |
| `PAR(6)` | `d0` |
| `PAR(7:9)` | `(m3, n3, B3)` |
| `PAR(10)` | `1/J` factor |
| `PAR(11)` (output) | helix amplitude, the distance from the rod |
| `PAR(12)` (output) | `c` |
| `PAR(13)` (output) | Re of the unstable eigenvalue |

```
make            # builds helix.exe and runs helix_check.py (AUTO_DIR defaults to ~/auto-07p; needs LAPACK)
python3 helix_check.py 0.05 3-pulse     # one family
```

`helix_check.py` works in three steps:

1. It seeds each family of `../../data/helix_fold_eps0.05.json` from the Python orbit at `w1 = 0.1`.
2. It continues the family downwards in `w1`, through the fold, and stops when the branch is back at `w1 = 0.1`
   or after `NMX = 3000` steps.
3. At 10 points of the AUTO branch it re-solves the Python shooting (an independent integrator) at AUTO's `w1`,
   starting from AUTO's `(delta, T, a)`.

Output: `helix_results.json`, and a one-line summary per family.

## Results (`eps = 0.05`, NTST = 300)

| family | AUTO fold `w1` (amplitude) | Python fold `w1` | end of the AUTO branch | max \|AUTO - Python\| |
|---|---|---|---|---|
| 1-pulse A | 0.01431 (0.02099) | 0.01431 | back at `w1 = 0.1`: `T = 19.972`, the 1-pulse B orbit | 8e-10 |
| 7-pulse | 0.05182 (0.07601) | 0.05181 | back at `w1 = 0.1`: `T = 53.88`, another 7-pulse orbit | 4e-8 |
| 5-pulse | 0.03192 (0.04682) | 0.03192 | stalls (MX) at `w1 ~ 0.0775`, `T ~ 51.8` | 4e-6 |
| 3-pulse | none | none | stalls (MX) at `w1 ~ 0.0156`, `T ~ 44.5` | 2e-5 |

- **The 5- and 7-pulse folds of task 3 are confirmed, and AUTO continues past them.** The Python continuation
  stopped just past each fold.
  - The 7-pulse partner returns to `w1 = 0.1` as a different 7-pulse orbit, with `T = 53.88` against 44.89.
  - The 5-pulse partner branch grows in `T` and gains pulses.
- **3-pulse: there is no fold down to `w1 = 0.0157`** (amplitude 0.023), which confirms the Python result.
  - Below about `w1 = 0.017`, `T` grows ever faster as `w1` decreases (`dT/dw1 ~ -2400` at `w1 = 0.0158`), and
    AUTO stalls.
  - `c` and the eigenvalue stay smooth there, so the helix does not degenerate.
  - This is consistent with the branch ending at a limiting `w1` with `T -> infinity` (for example at a
    heteroclinic connection), but that is not established.
  - The 5-pulse partner branch stalls in the same way.
- **The differences from Python are on the Python side.** They are below 1e-9 for short orbits. Near `T ~ 45-52`
  they grow to 1e-6-1e-5, but they do not change with NTST (300 vs 600). The Python shooting is poorly
  conditioned there: its own residual is 1e-8-1e-7, with `sigma_min ~ 3e-4`.
