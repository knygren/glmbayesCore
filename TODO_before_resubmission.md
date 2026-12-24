# To do before the next glmbayesCore submission (after the CRAN winter break)

The development version is now 0.7.0. If CRAN does not process the 0.6.0
submission, the next submission is 0.7.0; rewrite NEWS.md and cran-comments.md
to describe changes since CRAN 0.5.4 (or since 0.6.0 if it was accepted).

Added 2026-12-24. CRAN does not want packages to point users to non-CRAN
packages or repositories. Before resubmitting:

**Status 2026-12-24:** items 1-6 done. Remaining: run `devtools::document()`
(the man/*.Rd files still contain the old wording until regenerated), then item 7.

1. ~~Runtime messages naming lmebayesCore~~ -- done; messages now say the
   feature is "not supported yet"; tests updated.
2. ~~Help pages~~ -- roxygen text reworded; **run `devtools::document()`**.
3. ~~Vignettes~~ -- done.
4. ~~README.md~~ -- done: CRAN-only install, vignette links use `vignette()`
   (no R-universe URLs), lmebayesCore mentions removed.
5. ~~vignettes/Core-11.Rmd~~ -- done: CRAN repo only; GitHub install removed.
6. ~~inst/COPYRIGHTS~~ -- done: provenance now says "development fork".
7. Update DESCRIPTION `Date:`, rerun the local checks and win-builder devel,
   then submit (submissions reopen Jan 8, 2027).
