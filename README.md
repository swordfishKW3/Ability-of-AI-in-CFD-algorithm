# Ability-of-AI-in-CFD-algorithm
purely AI designed, CFD algorithm

I would like to test AI's self-developing ability in CFD algorithm. How fast can their algorithm be in standard compressible flow test cases?

## ASTRA vs. SU2 8.6.0

Both solvers reached the density residual target on all four supplied meshes.
Across the four cases, median process CPU times summed to **1.73 s for ASTRA**
and **20.52 s for SU2**. Including ASTRA's separate one-time mesh preparation
brings its total to **3.25 s**.

| Case | ASTRA updates | SU2 cycles | Final log₁₀ RMS density residual (ASTRA / SU2) | ASTRA CPU (s) | SU2 CPU (s) | ASTRA prep (s) |
|---|---:|---:|---:|---:|---:|---:|
| Wedge | 58 | 66 | −13.124 / −13.129 | 0.064 | 0.561 | 0.313 |
| NACA 0012 | 88 | 248 | −12.082 / −12.013 | 0.202 | 4.181 | 0.390 |
| Flat plate | 80 | 193 | −12.091 / −12.002 | 0.103 | 1.830 | 0.127 |
| RAE 2822 | 149 | 204 | −8.038 / −8.007 | 1.357 | 13.946 | 0.697 |

The [CPU measurements](GPT6.3-ASTRA-MAX/results/timing.csv) cover each solver
process from startup through output (user + system time), with five ASTRA runs
and three SU2 runs per case on one AMD EPYC 9V74 logical CPU. The solvers use
different discretizations and stopping tests, so one ASTRA update is not
equivalent to one SU2 cycle. See the [benchmark report](GPT6.3-ASTRA-MAX/README.md)
for physical comparisons and reproduction steps.

The plot shows convergence by iteration. Its ASTRA times cover only the
iteration loop, not the full process timed above.

![ASTRA and SU2 continuity residuals by iteration for all four cases](GPT6.3-ASTRA-MAX/results/convergence.png)

### How ASTRA reduces CPU time

ASTRA recomputes every flux and the full nonlinear residual at each update,
but reuses the approximate Jacobian and its incomplete LU (ILU) factors
between [scheduled rebuilds](GPT6.3-ASTRA-MAX/METHOD.md#cost-reduction).
The schedules were tuned on these four cases. For example, the flat plate
converged in 80 updates with only 3 factorizations.

Compared with **ASTRA rebuilding at every update**, reuse cut the sum of
median iteration-loop CPU times from **4.96 s to 1.52 s**. The per-case
speedups were **3.14×** (wedge), **3.32×** (NACA 0012), **3.80×** (flat plate)
and **3.22×** (RAE 2822). Both variants used the same CFL schedule and
stopping criteria. These speedups isolate reuse, not the difference from SU2.

## Compressible CFD cases

The [case catalog](cases/README.md) contains four SU2 meshes and configurations
covering Euler, laminar Navier–Stokes, and RANS flows. It includes setup,
execution, provenance, and limitations. The
[compressible CFD skill](.github/skills/compressible-cfd/SKILL.md) guides AI
agents working on algorithms and evaluating them against these cases.
