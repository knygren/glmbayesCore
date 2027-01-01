# Vignettes and Lean folders

| Vignette | Subject | Lean folder | Namespace | Checks |
|---|---|---|---|---|
| Core 03 | Likelihood-subgradient densities (Nygren and Nygren 2006) | `AcceptReject/LogConcaveGLM/` (planned) | `AcceptReject.LogConcaveGLM` | |
| Core 04 | Accept–reject for the dispersion in Gamma regression | `AcceptReject/GammaDispersion/` (planned) | `AcceptReject.GammaDispersion` | |
| Core 05 | Accept–reject for Gaussian regression with independent normal–gamma priors | `AcceptReject/IndepNormalGamma/` | `AcceptReject.IndepNormalGamma` | `Checks/IndepNormalGamma.lean` |
| Core 27 | TV bounds for Gaussian two-block Gibbs samplers (Nygren 2020) | `TwoBlockGibbs/GaussianTarget/` | `TwoBlockGibbs.GaussianTarget` | `Checks/GaussianTarget.lean` |
| Core 28-S02 | The two-block route and `m_convergence` | `Core28S02/` (plan only, parked) | | |
| Core 29 | Two-block Gibbs with log-concave group likelihoods | `TwoBlockGibbs/LogConcaveGroups/` (in progress) | `TwoBlockGibbs.LogConcaveGroups` | |

Folders are named after what the results are about, so that they stay
meaningful if vignettes are renumbered. Each folder names its vignette in
its file headers, `ASSUMPTIONS.md` and `PLAN.md`.
