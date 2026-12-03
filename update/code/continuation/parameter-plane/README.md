# Spectrum curves of the monodromy matrix

`spectrum.f90` replaces the draft `pp.f`, which is kept for reference only: it cannot run. Its defining
function `|mu_max|^2 - 1` is not regular, `FUNC` overwrites its unknown, and the eigenvalue sort uses an
uninitialised index.

The linear system is the one in `pp.f`, which has period `L = 4 pi / (1 + nu)`. Its monodromy matrix `M` has
`det M = 1` and a palindromic characteristic polynomial. With `s = mu + 1/mu` the spectrum is given by a cubic
`q(s)`, and each root `s` gives one pair of multipliers:

| root `s` | multiplier pair |
|---|---|
| real, in (-2, 2) | elliptic pair on the unit circle |
| real, outside [-2, 2] | hyperbolic real pair |
| complex | complex quartet |

The type changes only on these curves, which are chosen with `PAR(8)`:

| `PAR(8)` | defining function | event |
|---|---|---|
| 1 | `q(2)` | a pair passes through `mu = +1` |
| 2 | `q(-2)` | a pair passes through `mu = -1` |
| 3 | `disc q` | two `s` collide: a Krein collision inside (-2, 2), a real collision outside |
| 0 | `U(1) - PAR(1)` | scan in `m`, with the three functions monitored |

All three functions are polynomials in the entries of `M` (through Newton's identities), so they are smooth.
`M` is integrated with fixed-step RK4 (4000 steps). This keeps the functions smooth in the parameters, which
AUTO's difference Jacobian needs.

The unknown is `U(1) = m`. The parameters are:

- `PAR(2) = lambda`;
- `PAR(3..7) = eps0, alpha, beta, nu, rho`, as in `pp.f`.

`PVLS` outputs:

- `PAR(9..11)` = `q(2)`, `q(-2)`, `disc q`;
- `PAR(12)` = the number of elliptic pairs;
- `PAR(13)` = `max |mu|`.

```
make            # AUTO_DIR defaults to ~/auto-07p; needs LAPACK
python3 plot_spectrum.py    # -> ../../img/spectrum_curves.{png,pdf}
```

`spectrum.auto` runs in two steps:

1. It scans `m` at `lambda = 0.05` and marks the zeros of `disc q` as UZ points: `m = 1.89403` and `2.36118`.
2. From each UZ point it continues `disc q = 0` in `(lambda, m)` in both directions. The output is
   `spectrum_curves.dat`, with columns branch, lambda, m, `q(2)`, `q(-2)`, `disc`, elliptic pairs and `max|mu|`.

## Results (`nu = 1/3`, `eps0 = alpha = beta = rho = 0`)

- `q(2) > 0` and `q(-2) < 0` everywhere on a grid of `lambda` in [0.005, 0.4] and `m` in [1, 3.5]. So for
  `lambda > 0` no multiplier passes through `+1` or `-1`, and the only spectral curves are `disc q = 0`.
  On `lambda = 0`, `s = 2` is always a root (the trivial pair at `mu = 1`).
- The region where all six multipliers lie on `|mu| = 1` (three real `s` in (-2, 2)) is a wedge with two edges:
  - lower edge: from `(lambda, m) = (0, 2)`;
  - upper edge: `lambda -> 0` as `m -> infinity` (`m = 8.33` at `lambda = 0.0036`).

  Outside the wedge there is one elliptic pair and one complex quartet.
- The two edges meet at a cusp. There `q` has a triple root `s = -2`, so all six multipliers are at `mu = -1`.
  Solving for the triple root gives `(lambda, m) = (0.1111111, 1.7320507)`, which is `(1/9, sqrt 3)` to
  the accuracy of the integration. This is the same cusp as the end of the task 5 switching curve. `disc q` is
  singular at the cusp, so AUTO stops there with MX, at about 1e-3 from it.
