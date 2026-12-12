# GPT6.3-ASTRA-MAX

A single-threaded C++17 solver for the four steady, 2D ideal-gas
[cases](../cases/README.md). All four converged on the supplied mesh from
the prescribed uniform freestream. The sum of the four median CPU times in
the iteration loop was **1.5235 s**. Reusing the implicit factors reduced
time to convergence by a factor of **3.14–3.80** against the same executable
rebuilding them every update.

[Numerical method and sources](METHOD.md) · [Timings](results/timing.csv) ·
[All metrics](results/metrics.json) · [Convergence](results/convergence.png) ·
[Mach fields](results/mach.png) · [Surface comparisons](results/surfaces.png)

## Reproduce

Run from the repository root on Linux with GNU Make, g++ and Python 3.
The recorded run used GCC 14.2, Python 3.12, NumPy 2.3.5, SciPy 1.17.0
and Matplotlib 3.10.8. Install the Python packages in a virtual environment
if needed. Python handles geometry, execution and analysis. All flow
updates, including the turbulence equation and linear solves, run in C++.

```sh
cd GPT6.3-ASTRA-MAX
python3 -m pip install -r requirements.txt
make test
make run
make benchmark REPEAT=5
```

- `make test` runs numerical unit tests, a deliberate one-update failure
  and four full regressions against the archived references.
- `make run` writes per-case field, wall and history CSVs under `build/`.
  For one case use `make build/flow build/rae2822.mesh` followed by
  `build/flow build/rae2822.mesh build/example`. Exit codes 0, 1 and 2
  mean convergence, input or numerical error, and iteration limit.
- `make benchmark REPEAT=5` runs both timing variants plus a separate
  30-update extension per case. It writes `build/solver/` and
  `build/comparison/`. Use `make plots` to regenerate the comparison from
  the archived data alone. Both commands leave `results/` intact.

For fresh references, put the official [SU2 8.6.0 Linux OMP executable](https://github.com/su2code/SU2/releases/download/v8.6.0/SU2_v8.6.0_linux64-omp.zip)
on `PATH` and run the following from this directory.

```sh
make reference REPEAT=3
make benchmark REPEAT=5 REF=build/reference
```

[reference.py](reference.py) runs `SU2_CFD <case.cfg>` on fresh temporary
copies of the untouched inputs. The original SU2 cases were run first.
[Reference metadata](results/reference/reference.json) records the binary
and input SHA-256 digests, convergence and times. The archived histories
combine SU2 residuals with screen forces at six decimal places. The nodal
arrays preserve the single precision of SU2's VTU output.

## CPU time to convergence

Five independent starts per variant, alternating default and `--rebuild`,
on logical CPU 0 of an AMD EPYC 9V74. Each row gives the median CPU time
through convergence and that time divided by the update count. Each case
had identical counts across its five repetitions.

| Case | Nodes | Updates | ms/update | Solve CPU s | Factor builds | Rebuild updates | Rebuild CPU s | Speedup |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| Wedge | 3,750 | 58 | 0.721 | 0.04181 | 5 | 58 | 0.13134 | 3.14× |
| NACA 0012 | 5,233 | 88 | 1.796 | 0.15804 | 12 | 91 | 0.52501 | 3.32× |
| Flat plate | 4,225 | 80 | 0.971 | 0.07771 | 3 | 86 | 0.29532 | 3.80× |
| RAE 2822 | 13,937 | 149 | 8.362 | 1.24592 | 21 | 161 | 4.01226 | 3.22× |

The `std::clock` interval includes the initial and final residuals, numerical
assembly, factorization, substitutions, updates and convergence checks.
Each update recomputes the full nonlinear residual. Only the approximate
Jacobian and ILU factors are reused. The control keeps the same CFL
schedule and stopping rules. See [individual runs](results/solver/benchmark.json)
and the [refresh schedule](METHOD.md#cost-reduction). These parameters were
tuned on these four cases. More aggressive reuse failed to converge in
some development trials.

### Setup and SU2 context

The loop timer excludes mesh preparation, input, symbolic setup and final
field output. The C++ process column below includes input, setup and output.
Preparation is a separate one-time Python measurement per input. The
SU2 process column includes startup and VTU output, with three independent
single-thread runs per case. Both process columns use median user plus
system CPU time.

| Case | Prep CPU s | C++ process CPU s | SU2 process CPU s | SU2 cycles | SU2 flux, CFL, linear solver, multigrid |
|---|---:|---:|---:|---:|---|
| Wedge | 0.313 | 0.064 | 0.561 | 66 | HLLC MUSCL, 500, BCGSTAB 3, V |
| NACA 0012 | 0.390 | 0.202 | 4.181 | 248 | JST, 1000, FGMRES 5, full MG |
| Flat plate | 0.127 | 0.103 | 1.830 | 193 | Roe MUSCL, 10000, FGMRES 3, V |
| RAE 2822 | 0.697 | 1.357 | 13.946 | 204 | JST, 1000, BCGSTAB 3, V |

SU2 uses weighted least squares and `MGLEVEL=3`. Its cycle count includes
the first reported iteration 0. Here state 0 is the untouched freestream.
The discretizations, per-cycle work, file formats and convergence tests
differ. The speedup column above therefore uses only the controlled C++
comparison.

## Convergence and physical checks

| Case | Density log₁₀ RMS target | Final | SU2 final | Lift / SU2 | Drag / SU2 | Drag difference | Wall Cp RMSE vs SU2 |
|---|---:|---:|---:|---:|---:|---:|---:|
| Wedge | −13 | −13.124 | −13.129 | −0.252291 / −0.249527 | 0.044290 / 0.043953 | +0.77% | 0.00634 |
| NACA 0012 | −12 | −12.082 | −12.013 | 0.328781 / 0.328486 | 0.021437 / 0.021481 | −0.21% | 0.03451 |
| Flat plate | −12 | −12.091 | −12.002 | — | 0.001112 / 0.001084 | +2.58% | 0.00043 |
| RAE 2822 | −8 | −8.038 | −8.007 | 0.714882 / 0.724780 | 0.013341 / 0.013490 | −1.10% | 0.01044 |

The [stopping tests](METHOD.md#stopping-rule) include all flow equations,
the SA equation where applicable, boundary mass and energy balances, and
ten updates of force history. Maximum final absolute normalized mass and
energy imbalances were 2.14×10⁻¹⁰ and 2.63×10⁻¹⁰. Density and pressure
stayed positive. An additional 30 updates changed the reported lift and
drag coefficients by at most 1.75×10⁻⁷ and 1.67×10⁻⁸ respectively.
The benchmark verifies exact equality of all output coordinates with the
parsed input. The fixed-mesh requirement leaves grid sensitivity untested.

- **Wedge.** The specified inlet velocity and temperature give Mach 2.00283
  while the initial and reference Mach number is 2. For the 10° turn,
  weak-shock theory gives 39.257° and a pressure ratio of 1.70732.
  The computed angle is 39.181° and the ratio is 1.70743. SU2 gives
  39.139° and 1.70735. The fit uses the half-pressure-rise contour over
  0.8–1.42 m and the known corner. The ratio uses lower-wall nodes over
  0.9–1.4 m. The corner has local oscillations. Both walls contribute to
  forces through the reflected-state wall pressure.
- **NACA 0012.** Both calculations put the upper shock at x/c = 0.62876.
  The trailing edge dominates the pressure difference. Restricting the
  comparison to x/c ≤ 0.99 lowers the wall Cp RMSE to 0.00371.
- **Flat plate.** Over 0.1 ≤ x/L ≤ 0.9 the local friction coefficient has
  relative RMS differences of 0.084% against SU2 and 0.894% against the
  low-Mach Blasius approximation. Blasius gives integrated drag 0.001164.
  At the shared wall and symmetry node the computed friction is 0.01412
  while SU2 exports zero. That endpoint's half-panel contribution differs
  by 0.0000232, compared with a total drag gap of 0.0000279.
- **RAE 2822.** Linear interpolation along each surface gives a Cp RMSE
  of **0.10141** against all [103 measured pressures](results/taps.csv).
  SU2 gives 0.09859. The upper tap at x/c = 0.0002 contributes 82% of the
  solver's squared error and is retained. For x/c ≥ 0.01 the respective
  values are 0.03772 and 0.03045. The [data notes](data/README.md)
  document two matching public copies, the pressure sign convention and
  differences between the experiment and fully turbulent SA-noft2 model.

The RAE upper shock estimates are x/c = 0.53993 here, 0.55586 for SU2
and 0.5375 from the taps. Both airfoil comparisons use the midpoint of
the steepest positive upper-surface Cp slope between 0.35 and 0.80 chord.
The local node and tap spacing limits the precision of this estimate.

![Pressure and skin-friction comparisons](results/surfaces.png)
