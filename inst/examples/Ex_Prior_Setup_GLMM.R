## Prior_Setup_GLMM() — Block~1 / Block~2 prior calibration
## (big_word_club data from the suggested package bayesrules).
##
## For per-group measurement dispersion (dispformula = ~school_id), see the
## example in ?dGamma_list.

if (requireNamespace("bayesrules", quietly = TRUE)) {
  data(big_word_club, package = "bayesrules")

  dat <- big_word_club
  dat$school_id <- factor(dat$school_id)
  dat <- subset(
    dat,
    !is.na(score_ppvt) &
      !is.na(invalid_ppvt) & invalid_ppvt == 0L &
      complete.cases(dat[, c(
        "score_ppvt", "distracted_a1", "distracted_ppvt",
        "private_school", "title1", "free_reduced_lunch", "school_id"
      )])
  )

  form_lmer <- score_ppvt ~
    private_school + title1 + free_reduced_lunch +
    distracted_ppvt + distracted_a1 +
    free_reduced_lunch:distracted_a1 +
    (1 + distracted_ppvt + distracted_a1 || school_id)

  ## Keep full-rank schools
  design0 <- model_setup(form_lmer, data = dat)
  dat <- subset(dat, school_id %in% names(design0$groupef.rank)[design0$groupef.rank])
  dat$school_id <- droplevels(dat$school_id)

  ## Pooled measurement dispersion (dispformula = ~1, default)
  ps_pooled <- Prior_Setup_GLMM(
    form_lmer,
    data = dat,
    pop.pwt = 0.01
  )
  print(ps_pooled)
  names(ps_pooled$pop.prior_list)
}
