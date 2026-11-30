# To do: computational tasks

Status as of 30 November 2026. Parameters use the thesis scaling (eq. 6.8):
`m = M/sqrt(BT)`, `lambda = lambda B/(M T)`, `nu = B/C - 1 = 1/3`. The body-variable code uses
`K = 1`, `K3 = 3/4` and a rod `(m3, n3, B3)`, so `m = m3/sqrt(n3)` and `lambda = B3/(m3 n3)`.
The perturbation is axial compliance `1/K_a = eps` and shear compliance `1/J = 2 eps`, unless stated otherwise.

Background and results are in the master document (`integrability.tex`: helix homoclinics,
multi-pulse rod orbits, legacy code). Tasks are in rough order of priority.

---

## 0. Make `update/code/reversible_shooting/` self-contained

`make_helix_homoclinic.py` is on `main`, but its dependencies are not, so it does not run yet.

- [ ] Add the module `reversible_shooting.py`. Use the version with the `phase_ref` option in `Shooter`.
- [ ] Add the computation scripts `helix_amplitude.py`, `rod_multipulse.py` and `rod_multipulse_curve.py`, and the figure script `make_rod_multipulse.py`.
- [ ] Add `data/`: `comp1_eps{0.01,0.02,0.05,0.1}.json`, `comp2_eps0.1.json` and `curve3.json`.
- [ ] Add the 3D data and viewer scripts `make_homoclinic_3d.py` and `homoclinic_3d_template.html`. `make_homoclinic_3d_png.py` reads `homoclinic3d.json`, which `make_homoclinic_3d.py` writes.
- [ ] Add `requirements.txt` (numpy, scipy, matplotlib) and a short `README.md`.
- [ ] Make output paths consistent. The scripts currently write to `../img/`; choose `update/img/` or a local `img/`.
- [ ] Add a smoke test (`pytest`, a few seconds), and run it in CI:
  - `Rod(0)`: the straight rod `(1, 1, 0.3)` has the eigenvalue `kappa = 0.8182`.
  - `relative_equilibrium` converges for `small_helix(1, 1, 0.3, 0.1)` at `eps = 0.05`.
  - `Shooter.solve([0.57958, 19.9660, 1.6194])` at `eps = 0.05` gives a residual below `1e-9`. This uses the default `phase_ref=None`.

## 1. Helix homoclinics at the thesis parameters (link to thesis Fig. 6.7)

Goal: reproduce the multimodal solutions of thesis Fig. 6.7 / Table 6.6 as genuine homoclinic orbits to a small helix.

- [x] Add a `Rod` option for the thesis perturbation: `Rod.thesis(eps)`. **Correction:** the Fortran (`gamma = sigma = 0`) is
  *isotropic*, `iJ = iKa = eps`, not axial only. It matches `USRFUN_N` to 1e-8 under `n = x(1:3)`, `m = M x(4:6)`,
  `B = M lambda (-d2, d1, d3)`, `s = s_F/M`; axial only is off by 0.15 (`test_reversible_shooting.py`). For `gamma, sigma != 0`
  the Fortran moment equations match no diagonal compliance (`F(6)` has `sigma` where `gamma` is expected?).
- [x] Set the rod to `m = 1.7`, `lambda = 1/5`, which is `(m3, n3, B3) = (1.7, 1, 0.34)` with `K = 1`. Use the helix amplitude
  `w1 = 0.1`, then `0.05`. Helix rate `kappa = 0.464 ... 0.469`.
- [x] For `eps = 1e-2`, `1e-3` and `1e-4`, run `Shooter.guesses` (36 departure phases, `Tmax` about 150). Then run `solve`, and
  classify each solution by its number of pulses (`pulses()` with prominence 0.5). Done by `reversible_shooting/helix_thesis.py`
  (`helix_thesis.log`, `data/helix_thesis.json`): 222 distinct orbits. Almost all have an odd pulse number (1, 3, 5, ..., 11);
  there are a few 2-, 4-, 6- and 8-pulse orbits at `eps = 1e-2, 1e-3`, `w1 = 0.05`.
- [x] For each solution, report `T`, the transversality `sigma_min` and the return distance (in the log). Primary pair:
  `T = 32.9 ... 33.2`, `sigma_min ~ 0.86 eps` at every `eps` and `w1`. Shortest `T` per class (`w1 = 0.1`, `eps = 1e-2`):
  1, 3, 5, 7 pulses at 33.06, 54.77, 72.12, 95.54; at `eps = 1e-4`: 33.19, 63.81, 93.64, 119.55.
  Comparison with Table 6.6 is still **open** (see the note under acceptance).
- [x] Draw these orbits in the Fig. 6.7 style: `make_helix_thesis.py [eps] [w1]` writes `img/helix-thesis-3d.{png,pdf}`.
- [ ] Acceptance: `sigma_min > 0` for all 222. 178 of 222 return to `<= 1e-5` after `2T`, including all at `eps = 1e-4`
  and all 1-pulse orbits. The 44 failures (`T >= 63`, mostly `eps = 1e-2`) are conditioning, not real misses: `|G(T)| ~ 1e-10`
  and `R_a y(0)` is within 7e-7 of the helix, but the forward `ret` changes up to 100x between `rtol = 1e-12` and `1e-13`.
  Either replace the forward check with `|G(T)|` or Newton-polish with a variational Jacobian.
- [ ] Open: match the orbit classes and `T` to Table 6.6. This needs the thesis's definitions of `T` (half orbit? Fortran
  arclength `s_F = 1.7 s`?) and of "k-modal", and its `epsilon`/`d0`. If `T_F = 1.7 T` and `d0 = 1e-5`, the primary 45.67
  corresponds to `T ~ 26.9 + log(10)/kappa ~ 31.8` here, against 33.1 found.

## 2. Map the multi-pulse homoclinic orbits of the straight rod

So far there is one 3-pulse curve `eps(lambda)` (ending near `lambda = 0.277` as `eps -> 0`) and one 5-pulse point
`(lambda, eps) = (0.3, 0.094114)`, both at `m = 1`.

- [ ] Run `rod_multipulse.py` from several starting values (`eps0 = 0.1, 0.05, 0.02`, `Tmax = 150`) and at `lambda = 0.25, 0.3, 0.35`.
  This collects every sign change of the third condition `g` on every branch.
- [ ] Continue each zero in `lambda` with `rod_multipulse_curve.py` (generalise its starting point and file name).
  Use pseudo-arclength in `(lambda, eps)` instead of natural steps in `lambda`, so that folds can be passed.
- [ ] For each curve, record the pulse number, the end point on `eps = 0` (`lambda_0`) and `T` against `log(1/eps)`.
- [ ] Check the cascade hypothesis. For fixed `lambda`, the `N`-pulse zeros `eps_k` should accumulate at 0, with
  `log eps_k` roughly linear in `k`. The spacing should be set by the spectator phase over a passage,
  `Omega * log(1/g)/kappa`.
- [ ] Plot all curves in the `(lambda, eps)` plane, labelled by pulse number.

## 3. Continue the helix multi-pulse families

- [ ] Extend `helix_amplitude.py` to the 3-, 5- and 7-pulse orbits. Find their fold amplitudes and compare them with
  the primary fold `a* ~ 0.43 eps`.
- [ ] Continue the primary pair in `lambda` at fixed `eps` and helix amplitude, across `m = 1 ... 1.7`, to
  connect `(1, 0.3)` with the thesis parameters `(1.7, 0.2)`.
- [ ] Add a small pseudo-arclength driver (`continuation.py`) shared by tasks 2 and 3. It should have a tangent predictor,
  a Newton corrector with a bordered Jacobian, and fold detection by sign change of `det`.

## 4. Analytic checks that need numerics

- [ ] **Reversible Mel'nikov derivative.** Along the integrable (`eps = 0`) helix homoclinic family parametrised by
  `delta`, compute `M(delta) = \int {I2, H1}(gamma_delta(s)) ds` by quadrature. Check that it is odd about the
  reversible `delta*`, and that `M'(delta*)` predicts `sigma_min ~ 0.24 eps`. This turns the transversality into a
  first-order formula.
- [ ] **Splitting prefactor.** Evaluate the first-order splitting formula for the straight rod by residues at
  `s = +- i pi/(2 kappa)`, using the closed-form Euler angles. Compare with the numerical `g ~ 0.193 eps` at `(1, 0.3)`
  and with the prefactor of about 7.6 near the threshold.

## 5. Bifurcation diagram on other leaves

- [ ] Generalise `update/code/bifurcation/` from the single leaf to a grid of leaves. Parametrise the leaves by
  `(m, lambda)` of their aligned straight rod.
- [ ] For each leaf, continue the focus-focus helix arc from the rod. Record whether it ends at an HH helix or at the
  anti-aligned rod.
- [ ] Locate the switching curve in the `(lambda, m)` plane (bisection in `m` at fixed `lambda`). Check that it ends at the cusp
  `(1/9, sqrt(3))`.

## 6. Legacy Fortran and AUTO

- [ ] `shooting/`: add the third reversibility condition `e31(T) = 0`, with the reversor angle or a third parameter
  as an extra unknown (3x3 Newton). Remove the hard-coded path `/home/dave/auto/97/...` in `postprocess.f`, and read
  parameters from a file instead of the source. Document that for `eps > 0` the two-condition orbits are near-homoclinic.
- [ ] `continuation/mag.f`: the top-level file is broken. `F(7..9)` is overwritten, `F(14..16)` is never set, and the
  indices are misaligned. Replace it with `enoc/mag.f`, or fix the indices against it.
- [ ] Port to AUTO-07p: build from source (github.com/auto-07p/auto-07p), convert the `.auto` scripts to Python 3
  (`print(...)`), and replace the AUTO-97 `fcon` / `f77` build with AUTO-07p's `@r` / `make` conventions.
- [ ] Then use AUTO's homoclinic continuation (HomCont, `IPS = 9`) as an independent check of tasks 2 and 3.

## 7. CI

- [ ] `.github/workflows/makefile.yml` installs `auto-07p` with apt, which does not exist. Replace it with:
  - a Python job (`pip install -r requirements.txt`, then `pytest` for task 0);
  - a Fortran job (`apt install gfortran liblapack-dev`, then `make -C shooting`).
  Build AUTO-07p in CI only once task 6 is done.

---

### Reference values (`(m, lambda) = (1, 0.3)`, `nu = 1/3`)

| quantity | value |
|---|---|
| straight-rod decay rate `kappa` | 0.8182 |
| primary helix orbit, `eps = 0.05`, amplitude 0.1 | `delta = 0.57958`, `T = 19.966`, `alpha = 1.6194` (default eigenvector phase) |
| transversality of the primary helix orbit | `sigma_min ~ 0.24 eps` |
| fold amplitude of the primary helix pair | `a* ~ 0.43 eps` |
| splitting of the rod's primary orbit | `g ~ 0.193 eps` |
| 3-pulse rod orbit | `eps = 0.016927`, `T = 32.550` (`delta = 0`, `phase_ref = 3`) |
| 5-pulse rod orbit | `eps = 0.094114`, `T = 40.237` |
| Fortran two-condition defect, `m = 1.7`, `lambda = 0.05`, `eps = 0.1` | `e31(T) = 4.7e-4` |
