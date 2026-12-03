# shooting (working copy of the legacy `shooting/`)

Reversible shooting from the straight rod in the thesis model (quaternion frame, Fortran arclength).
The original at the repository root is unchanged. Changes in this copy:

- **Parameters from a file.** `./run [file.nml]` reads the namelist `&params` from `shooting.nml`, or from the given
  file. The parameters are no longer hard-coded, and the initial guess is no longer read interactively.
- **Third condition (`ncond = 3`).** `newton3.f` solves `F1 = M1 = e31 = 0` (or `F2 = M2 = e32 = 0` for `R = 2`)
  for `(delta, T, p)`, where `p` is lambda (`ifree = 1`) or epsilon (`ifree = 2`).
  - The extra unknown has to be a parameter: for the straight rod the reversor angle is the same symmetry
    direction as delta.
  - With `ncond = 2` (the legacy mode) the omitted third condition is printed. For `epsilon > 0` it is not zero,
    so the two-condition orbits are only near-homoclinic: e.g. `e31 = 4.674e-4` at `m = 1.7, lambda = 0.05,
    eps = 0.1`.
- **Variational equations (`newton.f`) fixed.** The O(lambda eps) terms of F(11), F(13), F(21), F(22) and F(23)
  had wrong signs and factors. Newton now converges quadratically: 4 iterations instead of 20+.
- **`postprocess.f` fixed:**
  - the factor 2 in F(2) of `USRFUN_P` is removed;
  - the undefined `T` in the rotation number is replaced by `xT`;
  - the `xR`/`xD` labels are no longer swapped.
- **Output paths.** `parameters.dat` and `mag.dat` are written to the working directory instead of
  `/home/dave/auto/97/...`. `parameters.dat` holds `(nu, rho, m, lambda, eps, T, D, R)`, the order read by
  `../continuation/mag.f`. `mag.dat` holds the 16-dimensional solution `(F, M, E3, q, X)` for AUTO.

## Check

`example_three_conditions.nml`, at `m = 1.7, eps = 0.1`, converges in 3 iterations to `lambda* = 0.0516759039`, with
`|G| < 1e-12`. The independent Python shooting (`../reversible_shooting`, `Rod.thesis`) gives `lambda* = 0.0516759`.

    make && ./run example_three_conditions.nml

## Inputs from the thesis and the continuation

| file | source | result with this code |
|---|---|---|
| `thesis_primary.nml` | Table 6.6 primary, `T = 45.67` (thesis `delta` not recorded) | `delta = 4.91683`, `T = 47.5622` |
| `thesis_bimodal.nml` | Table 6.6 bimodal (R2): `delta = 2.653258` (or 2.527768), `T = 73.78479` | `T = 80.2021` (82.2475 from the other `delta`) |
| `thesis_trimodal.nml` | Table 6.6 trimodal: `delta = 4.847755` (or 0.01053711), `T = 102.0591` | `T = 89.9998` (R1 and R2, either `delta`) |
| `continuation_point.nml` | AUTO continuation point, `eps = 0.0820154` | `lambda* = 0.0565473`, `T = 122.3225` (three conditions) |

All thesis files use the Table 6.6 parameters: `nu = 1/3`, `m = 1.7`, `eps = 1e-4`, `lambda = 0.2`, start amplitude
`1e-5`. The thesis `(delta, T)` values are used as initial guesses. They are not solutions of this code: the first
Newton step is large, and the converged `T` differs by +1.9, +6.4/+8.5 and -12.1. The original legacy code gives the
same values (47.5621782824 for the primary). The long orbits stop at Newton steps of about 1e-7 rather than 1e-12,
which is the precision limit of plain shooting for orbits this long. All are near-homoclinic: the third condition is
about 1e-4, roughly 1.4 eps.
