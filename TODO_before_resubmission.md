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

## Later (not for the 0.7.0 resubmission)

- **[FIX APPLIED 2026-12-25, awaiting test run] `Prior_Setup_GLMM(start = ...)` also passes `start` to the null intercept model.**
  The random-intercept-only null fit has fewer parameters than the full model, so
  full-model starting values (e.g. `getME(fit, c("theta", "fixef"))`) will not fit it.
  Pass `start` to the full-model reference fit only.
- **Default optimizer for non-Gaussian reference fits.** Gaussian fits default to
  `bobyqa` with `maxfun = 2e5`; non-Gaussian fits keep `glmer`'s default
  (`bobyqa` then `Nelder_Mead`). Consider the same `bobyqa` default for both, after
  checking that the Poisson and logit demo reference fits (and so the default priors)
  are unchanged.
- **[FIX APPLIED 2026-12-25, awaiting test run; also added automatic restart and a Hessian-vs-RX vcov check] Remedy in docs and error message for unconverged reference fits.** Mention
  `control = lme4::glmerControl(...)` (optimizer, and `check.conv.grad` after checking
  with `lme4::allFit()`) in `?Prior_Setup_GLMM` and in the "requires converged
  glmer reference fits" error. See lmebayes demo Ex_27 for a worked case.
- **[FIX APPLIED 2026-12-25, awaiting test run] Gamma GLMMs cannot be fitted through `glmerb()`/`rglmerb()`.** The two checks
  contradict each other: `.lmebayes_resolve_group_dispersion()` (rlmerb_helpers.R)
  requires a dispersion for `Gamma()`, while `glmerb_posterior_mode()`
  (lmebayes_posterior_icm.R) rejects any `group.dispersion` for non-Gaussian
  families. The posterior-mode code below that check already passes a per-group
  dispersion into each group's `rglmb()` fit, and the indexed sweep reads
  `disp1` for Gamma, so the fix is probably to allow a scalar dispersion for
  Gamma in `glmerb_posterior_mode()`, then confirm it reaches the sweep and the
  DIC (`fit$prior$group.dispersion`) and add a test. Test case: lmebayes
  `data-raw/test_gamma_autoclaims.R` (insuranceData::AutoClaims, phi about 2).
  Update `?glmerb` (`dispersion_ranef`) to match.
