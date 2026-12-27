# Numerical validation of mada2

These scripts are not part of the installed package. Run them from the package
root, for example `Rscript validation/02_quadrature_nodes.R`. Results below are
from R 4.3.3 on Linux, 27 December 2026.

| Script | What it checks | Result |
| --- | --- | --- |
| `02_quadrature_nodes.R` | Log likelihood and gradient against a much finer lattice, 2,000 random configurations of 12 studies of mixed types, scales from 0.02 to 6 and correlations up to ±0.9999 | Largest error of the log likelihood 3e-9 and of the gradient 6e-7, uniformly in the scales. Agreement with a fixed fine grid to 1e-9 |
| `03_optimizer.R` | Screening of the starting values on a coarse lattice against running every start on the full lattice, 600 simulated meta-analyses (8 to 66 studies, over half with an estimate on the boundary) | Same maximum in all 600: log likelihoods within 1.5e-6, medians within 1.2e-5. No failure to converge |
| `04_symmetry_and_special_cases.R` | Exchange of the two measures, `NA` versus zero, permutation of the studies, a mixture of both kinds of incomplete studies, no complete study | Results exchanged or unchanged as they should be |
| `05_simulation.R` | Bias and coverage when completeness depends on the observed measure, for studies without specificity and, mirrored, without sensitivity | All studies: bias at most 0.002, coverage 0.945 and 0.950. Complete studies: bias -0.087, coverage 0.627 |
| `06_mada.R` | Complete studies against `mada::reitsma()` | Close for large studies (specificity 0.782 against 0.779 in `AuditC`); different for small studies with zero cells, where mada relies on a normal approximation and a continuity correction |

The tests in `tests/testthat` check the estimates for the breast imaging data
against reference values computed independently.

## Speed

Fitting the 23 ultrasound studies takes about 0.04 second and the analysis of
design bias on 11 values about 0.5 second. The simulation of `05_simulation.R`
(1,000 replicates, two fits each) takes about 30 seconds on four cores.

The integrals are computed by a trapezoidal rule on a lattice centred at the
mode of each study's integrand and scaled by its curvature. The spacing is set
from the width of the peak and from the distance to the poles of the logistic
function, so the accuracy does not degrade for large scales, and a complete
study needs about a thousand points instead of the 90,601 of a fixed grid.
Adaptive Gauss-Hermite quadrature with 41 nodes per dimension was tried first:
it was no faster and lost accuracy for scales above 2.
