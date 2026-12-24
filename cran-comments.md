# CRAN submission comments — glmbayesCore 0.6.0

## Summary

Update from 0.5.4 (current CRAN version). The main addition is posterior
samplers for Bayesian linear and generalized linear mixed models with one
grouping factor and known between-group variances (`rlmerb()`, `rglmerb()`,
their setup functions and engines); see NEWS.md.

New Imports: lme4, Matrix, reformulas and glmmTMB (model setup and reference
fits, public APIs only) and loo (Pareto smoothed importance sampling). The
methods and packages used are cited on the package help page and in
inst/CITATION. Authors@R lists the authors of code shipped in the package
(see inst/COPYRIGHTS).

OpenCL support remains optional; without it, all computation runs on CPU.

The NOTE shown for 0.5.4 on r-devel-linux-x86_64-fedora-clang ("Please
ensure forceSymbols = TRUE in dynlib 'glmbayesCore'") is addressed: the
package's init routine now calls `R_forceSymbols(dll, TRUE)`, and all
`.Call()` uses go through the registered symbols.

## Test environments

| Environment | R version | Result |
|---|---|---|
| Local Windows 11 x64, `devtools::check(cran = TRUE)` | 4.6.0 RC (2026-04-22 r89945 ucrt) | 0 errors, 0 warnings, 0 notes |
| Local Windows 11 x64, `R CMD check --as-cran` with vignettes, manual and remote checks | 4.6.0 RC (2026-04-22 r89945 ucrt) | 0 errors, 0 warnings, 0 notes |
| win-builder release | 4.6.2 (2026-10-29 ucrt) | Status: OK (0 errors, 0 warnings, 0 notes) |
| win-builder devel | R-devel (2026-12-23 r91149 ucrt) | Status: OK (0 errors, 0 warnings, 0 notes) |
| win-builder oldrelease | 4.5.3 (2026-03-11 ucrt) | Status: OK (0 errors, 0 warnings, 0 notes) |

### R-universe

Built and checked from commit d4155ff, the same sources as this
submission. All 14 CRAN-relevant targets pass with no errors, warnings or
notes:

| Target | Result |
|---|---|
| source / vignettes | OK |
| linux-release-x86_64 | OK |
| linux-release-arm64 | OK |
| linux-devel-x86_64 | OK |
| linux-devel-arm64 | OK |
| macos-release-x86_64 | OK |
| macos-release-arm64 | OK |
| macos-oldrel-x86_64 | OK |
| macos-oldrel-arm64 | OK |
| windows-release-x86_64 | OK |
| windows-release-arm64 | OK |
| windows-devel-x86_64 | OK |
| windows-devel-arm64 | OK |
| windows-oldrel-x86_64 | OK |

The only failure is the wasm-release (webR) target, which CRAN does not
build.

## R CMD check results

0 errors | 0 warnings | 0 notes

---
_This file is listed in `.Rbuildignore` and is not included in the built source
tarball. When submitting, paste the content above into the “Optional comments”
field on the CRAN submission form at_
https://cran.r-project.org/submit.html
