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
