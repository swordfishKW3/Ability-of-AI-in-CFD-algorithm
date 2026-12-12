# RAE 2822 pressure data

[rae2822.csv](rae2822.csv) contains all 103 tabulated surface pressures in the
order of the NPARC Alliance RAE 2822 validation problem. The first 53 rows run
from the upper trailing edge toward the nose, row 54 is the nose and the
remaining 49 run along the lower side. Coordinates are fractions of chord.

The experimental source is P. H. Cook, M. A. McDonald and M. C. P. Firmin
(1979), “Aerofoil RAE 2822 — Pressure distributions, and boundary layer and
wake measurements,” in *Experimental Data Base for Computer Program Assessment*,
AGARD Advisory Report 138, Appendix A6. See the
[NPARC validation archive](https://www.grc.nasa.gov/WWW/wind/valid/raetaf/raetaf.html).
The case uses the archive's computational values of Mach 0.729 and incidence
2.31 degrees. The tunnel experiment and this fully turbulent calculation
differ in wall corrections and transition treatment.

The NASA site returned HTTP 403 in the build environment. The numerical rows
were retrieved from two public copies of the archive's `cp.exp.gen` and
compared element by element. Both had seven header lines and identical numbers.

| Copy | SHA-256 of download |
|---|---|
| [Study 1, JeanCMthomasio](https://raw.githubusercontent.com/JeanCMthomasio/RAE2822/d2c7dbd6b0a73387d3003a8f9c70155a4b6282ea/studies/study_1/cp.exp.gen) | `498b8ccc63348bc5b1007f5c5d61cdd24283159a728f1f56c17b8ba73ed3658b` |
| [Validation, JasonTLe](https://raw.githubusercontent.com/JasonTLe/rae2822/3ca5f02037058bca801cd7105efd859f66dc0cf5/validation/cp.exp.gen) | `739bbec6bd8775240bcf571fc8356701cab4c773c4e3d3b21deea5a3f627f001` |

The archived plotting ordinate is positive on the suction plateau and negative
at stagnation. We negated the second column to obtain conventional
$C_p=(p-p_\infty)/q_\infty$, retaining all four decimal places. In particular
the upper tap at $x/c=0.0002$ is **−0.4219** after conversion. Its sign looks
unusual beside the neighboring taps. Both copies agree, so the full-sample
errors include it unchanged. [taps.csv](../results/taps.csv) contains the
measurement and both numerical predictions evaluated at each tap.
