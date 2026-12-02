# HomCont check of the straight-rod N-pulse curves (todo task 6)

This folder holds an independent check of task 2. It recomputes the curves eps(λ) of N-pulse orbits homoclinic to the straight rod with AUTO-07p's homoclinic continuation (HomCont, `IPS = 9`).

The check:

- uses the same model as `update/code/reversible_shooting`, namely Rod(eps) with 1/J = 2 eps, 1/K_a = eps, K = 1 and K3 = 3/4;
- solves a different problem, the whole orbit with projection boundary conditions at both ends;
- does **not** impose reversibility;
- uses a different method, global collocation.

```
make check                 # build rod.exe (with the patched HomCont) and run curves 0 and 1
make check CURVES="3:0.03" # another curve of ../../data/rod_curves.json, seeded near eps = 0.03
```

This needs AUTO-07p built in `~/auto-07p`; set `AUTO_DIR` to use another location. One curve takes about a minute.

## Set-up (`rod.f90`, `c.rod.1`)

- **Coordinates.** They are shifted so that the rod sits at u = 0 for every λ (`IEQUIB = 0`).
- **Projection conditions.** `NUNSTAB = 2` and `NSTAB = 7`. The equilibrium has a saddle-focus quartet and 5 centre eigenvalues: three zeros from the Casimirs and the integrals, and a pair at ±0.92i. All 7 non-unstable directions are treated as "stable".
- **Rotation phase.** Rotation about e3 is a continuous symmetry. A user integral `ICND` fixes it: ∫(u − u_old)·X_m3(u_old) ds = 0.
- **Unfolding parameter μ.** It enters as `PAR(3)`, through the term μ |y − y0|² ∇H. The system is conservative, so one of the two end conditions is redundant. μ supplies the missing unknown. Because dH/ds = μ |y − y0|² |∇H|², μ = 0 on every true homoclinic orbit. AUTO returns |μ| < 1e-15 throughout. Without μ the Jacobian is singular. A plain μ ∇H does not work either, because it moves the equilibrium.
- **Continuation.** `ICP = [2, 1, 3]` continues in (λ, eps, μ). The truncation time `PAR(11)` stays fixed at the seed's full orbit time.
- **Patch to HomCont** (`homcont_prjctn.patch`, applied to a copy in `build/`; the AUTO install is unchanged). With the degenerate centre, the Schur basis that `PRJCTN` uses for the 7-dimensional subspace can rotate between calls. Beyn's continuity normalisation then divides by a singular matrix, and the run ends in NaN after a few steps. The patch restarts the normalisation from the new basis when that matrix is singular. The new basis spans the same subspace, so the boundary conditions are unchanged.

## Results (`homcont_results.json`)

| curve | pulses | HomCont points | eps range | max \|μ\| | max \|λ_HomCont − λ_shooting\| |
|---|---|---|---|---|---|
| 0 | 3 | 300 | 0.0052 – 0.090 | 2e-16 | 4.5e-7 |
| 1 | 5 | 300 | 0.026 – 0.105 (through a fold in eps) | 3e-16 | 1.3e-7 (2.3e-6 at the fold) |

In each row, λ_shooting is the Python three-condition shooting solved at the same eps. The differences come from the fixed truncation time and the start distance (~1e-6). The HomCont curves agree with task 2's curves.

## Not checked here: task 3 (helix orbits)

The helix orbits are homoclinic to the helix's twist orbit. In the frame that rotates with the twist, that orbit is a circle of equilibria. A reversible orbit leaves the helix y_h and arrives at a *rotated* copy Q_θ y_h, where θ varies along a family.

HomCont needs both ends at the same equilibrium, or at two equilibria fixed in `PAR(12:29)`. A free end equilibrium is possible only with `IEQUIB = -2`, which is singular here because the equilibria are not isolated. So a HomCont check of task 3 would need custom end conditions, which would no longer be an independent use of HomCont.
