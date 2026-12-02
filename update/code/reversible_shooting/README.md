# Reversible shooting for homoclinic orbits of the conducting rod

Python code for the reversible homoclinic orbits of the Kirchhoff rod in a magnetic field. It covers the
helix homoclinics and the multi-pulse orbits of the straight rod. Task list and results: `../todo.md`.

## Setup

    pip install -r requirements.txt
    python3 -m pytest -q          # a few seconds

## Layout

All scripts read and write paths relative to their own location, so they can be run from any directory:
data in `../data/`, figures in `../img/`. Logs are written next to the scripts.

| file | purpose |
|---|---|
| `reversible_shooting.py` | the module: `Rod` (`Rod(eps)`, `Rod.thesis(eps)`), relative equilibria (helices), `Shooter` (residual `G = (m.u_a, n.u_a, B.u_a)` at `T`), diagnostics (`transversality`, `count_pulses`, `mirror_distance`, `accepted`) |
| `continuation.py` | pseudo-arclength driver (tangent predictor, bordered chord Newton, fold location) |
| `helix_amplitude.py` | primary helix orbits continued in the helix amplitude |
| `helix_thesis.py`, `make_helix_thesis.py` | helix homoclinics at the thesis parameters `(m, lambda) = (1.7, 0.2)` (task 1) |
| `rod_multipulse.py`, `rod_multipulse_curve.py`, `cascade_extend.py` | N-pulse orbits of the straight rod: scans in eps, curves in `(lambda, eps)`, cascade (task 2) |
| `helix_continuation.py` | helix multi-pulse fold amplitudes and the homotopy to the thesis parameters (task 3) |
| `make_rod_multipulse.py`, `make_helix_homoclinic.py`, `make_continuation_figs.py` | figures |
| `test_smoke.py`, `test_reversible_shooting.py` | tests (smoke tests; thesis perturbation against the Fortran right-hand side) |

`../make_homoclinic_3d.py` writes `../data/homoclinic3d.json` (3D centrelines), and `../make_homoclinic_3d_png.py`
draws them. The HTML viewer template `homoclinic_3d_template.html` is not in the repository.

`../shooting/` is a copy of the legacy Fortran `shooting/` at the repository root, which is left unchanged.
Build it with `make -C ../shooting`; it needs gfortran, LAPACK and BLAS.
