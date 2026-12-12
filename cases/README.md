# SU2 compressible flow cases

These are starting points from the SU2 regression test suite, not guaranteed
validation results. All are steady, two-dimensional, compressible cases:

| Directory | Flow | Configuration | Mesh |
| --- | --- | --- | --- |
| `wedge` | Euler, Mach 2 supersonic wedge, HLLC | `inv_wedge_HLLC.cfg` | `mesh_wedge_inv.su2` |
| `naca0012` | Euler, Mach 0.8 transonic airfoil, JST | `inv_NACA0012.cfg` | `mesh_NACA0012_inv.su2` |
| `flatplate` | Laminar Navier–Stokes, Mach 0.2 flat plate, Roe | `lam_flatplate.cfg` | `mesh_flatplate_65x65.su2` |
| `rae2822` | RANS with Spalart–Allmaras, Mach 0.729 airfoil, JST | `turb_SA_RAE2822.cfg` | `mesh_RAE2822_turb.su2` |

## Run

Install [SU2](https://su2code.github.io/download/) and make `SU2_CFD` available
on `PATH`. The configurations are from SU2 **v8.6.0**; other versions may
require changes. Run from a writable copy of a case directory because mesh
paths are relative to the working directory and SU2 writes output there:

```sh
cp -R cases/wedge /tmp/su2-wedge
cd /tmp/su2-wedge
SU2_CFD inv_wedge_HLLC.cfg
```

Use the corresponding directory and configuration from the table for the
other cases. Choose a fresh output directory for each run. The original
iteration limits are retained (up to 99,999 for RAE2822); a shorter run in a
copied configuration is useful for a smoke test but is not a converged
reference. Review residuals and physical quantities as described in the skill
before comparing results. SU2 is not bundled.

## Provenance and license

Configurations were downloaded from
[SU2 v8.6.0, commit `7048fd35`](https://github.com/su2code/SU2/tree/7048fd35f56d4bf52e586429d6746a36a10255f8/TestCases)
and meshes from
[SU2 TestCases, commit `4d2b3728`](https://github.com/su2code/TestCases/tree/4d2b3728e93f657199c9eec1919c4a752e1159cb).
Their upstream paths are respectively `euler/wedge`, `euler/naca0012`,
`navierstokes/flatplate`, and `rans/rae2822` beneath those links. The wedge
configuration changes only `MESH_FILENAME` and `MESH_FORMAT` to use the
included SU2 text mesh rather than the upstream CGNS mesh; all other case
files are unchanged. The upstream projects distribute these files under the
GNU LGPL 2.1; see [COPYING](COPYING) and the
[SU2 license](https://github.com/su2code/SU2/blob/7048fd35f56d4bf52e586429d6746a36a10255f8/LICENSE.md).
