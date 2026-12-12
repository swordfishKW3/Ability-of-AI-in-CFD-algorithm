---
name: compressible-cfd
description: Guide development and evaluation of compressible CFD algorithms using the bundled SU2 cases.
---

# Development principle

1. You cannot change the mesh or initial field for acceleration.
2. write an exact description of your developed algorithm.
3. when you use other's idea, correctly citing that paper.
4. Always solving the compressible flow equationa with ideal gas.
5. use CPP for the solver, give comment for human review.
6. Do not read other AI's algorithm (seperated by different folder)

# Compressible CFD algorithm development

Use this skill when designing, implementing, or assessing a compressible flow
solver or numerical method. The [case catalog](../../../cases/README.md) describes
the supplied SU2 inputs and how to run them.

1. State the governing equations, dimensionality, equation of state, units,
   flow regime, and assumptions. Distinguish inviscid Euler, laminar
   Navier–Stokes, and RANS with its turbulence model.
2. Define conservative variables, numerical fluxes, reconstruction and
   limiters, viscous discretization where applicable, time integration, and
   boundary conditions. Preserve conservation across faces and monitor density
   and pressure positivity; do not assume shock capturing guarantees either.
3. Check mesh connectivity, orientation, boundary names, and configuration
   settings before running. Match the physical setup and reference quantities
   when comparing a new solver to SU2; the SU2 files are not input files for
   arbitrary solvers.
4. Run the unmodified reference in an isolated directory first. Record the SU2
   version, mesh, configuration, commands, numerical settings, and convergence
   history. Change one aspect at a time and retain the baseline.
5. Examine residuals, conservation or mass balance, and relevant quantities
   such as lift, drag, pressure distribution, shock position, or wall friction.
   A completed run or low residual alone does not establish correctness.
   Check mesh and iteration sensitivity and compare with analytical or
   experimental data when available. Report non-convergence and limitations;
   never invent reference values or claim validation without evidence.
