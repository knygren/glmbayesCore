module

public import AcceptReject.IndepNormalGamma.Mass
public import StatLean.ComputationalStatistics.MonteCarlo.RejectionSampling

/-!
# Core 05, Theorem 2: exact sampling of the marginal (and truncation)

**Theorem 2.** Under Assumption A (and `b₀ > 0`), for the envelope on any
finite grid (`K + 1 ≥ 1` anchors, in any order), accept–reject with proposal
`q = q̃/Z_U` and acceptance probability `e^ℓ/q̃` returns an exact draw from
the marginal of `ψ = log τ`, whose density is `e^ℓ/Z_ℓ`, and a candidate is
accepted with probability `Z_ℓ/Z_U` (`theorem2`).

**Section 4 (truncation).** The same holds on any measurable window `W` of
positive length: restricting both the target and the envelope to `W` gives
exact draws from the truncated marginal, accepted with probability
`Z_{ℓ,W}/Z_{U,W}` (`theorem2_window`).

The correctness of accept–reject itself (Core 05's condition (a) with
`0 ≤ h̃ ≤ 1`, as in Nygren (2006), Claim 2) is the standard result of
von Neumann (1951) and Devroye (1986, §II.3), taken from Stat-Lean
(`rejectionSampling_conditionalLaw`, `rejectionSampling_acceptProb`), where
it is proved. Stat-Lean writes the accept test in the multiplicative form
`u · c · q(ψ) ≤ p(ψ)`; for `u > 0` and `q̃(ψ) > 0` this is Core 05's test
`log u ≤ ℓ(ψ) - U(ψ)`, with `U = log q̃` (`accept_iff`).

That accepted draws from independent rounds are independent, and that the
number of rounds is geometric, is not formalized (`ASSUMPTIONS.md`, G1′).

The general step is `acceptReject_real`: for real densities `0 ≤ f ≤ g`, both
integrable and measurable, with `∫ f > 0`, accept–reject of `g/∫g` for
`f/∫f` is exact with acceptance probability `∫f/∫g`.
-/

@[expose] public section

open Real MeasureTheory ProbabilityTheory Set
open StatLean.ComputationalStatistics

namespace AcceptReject.IndepNormalGamma

/-- **Accept–reject for real densities.** If `0 ≤ f ≤ g` are measurable and
integrable with `∫ f > 0`, then accept–reject with proposal density
`g/∫g`, target `f/∫f` and constant `∫g/∫f` is exact: conditionally on
acceptance the draw has density `f/∫f`, and the acceptance probability is
`∫f/∫g`. -/
theorem acceptReject_real {f g : ℝ → ℝ} (hf : Measurable f) (hg : Measurable g)
    (hf0 : ∀ x, 0 ≤ f x) (hfg : ∀ x, f x ≤ g x) (hfi : Integrable f) (hgi : Integrable g)
    (hZf : 0 < ∫ x, f x) :
    (ProbabilityTheory.cond
        ((volume.withDensity fun x => ENNReal.ofReal (g x / ∫ y, g y)).prod uniform01)
        (rejectionAccept (fun x => ENNReal.ofReal (f x / ∫ y, f y))
          (fun x => ENNReal.ofReal (g x / ∫ y, g y))
          (ENNReal.ofReal ((∫ y, g y) / ∫ y, f y)))).map Prod.fst
      = volume.withDensity (fun x => ENNReal.ofReal (f x / ∫ y, f y)) ∧
    ((volume.withDensity fun x => ENNReal.ofReal (g x / ∫ y, g y)).prod uniform01)
        (rejectionAccept (fun x => ENNReal.ofReal (f x / ∫ y, f y))
          (fun x => ENNReal.ofReal (g x / ∫ y, g y))
          (ENNReal.ofReal ((∫ y, g y) / ∫ y, f y)))
      = ENNReal.ofReal ((∫ y, f y) / ∫ y, g y) := by
  set Zf := ∫ y, f y with hZf_def
  set Zg := ∫ y, g y with hZg_def
  have hg0 : ∀ x, 0 ≤ g x := fun x => (hf0 x).trans (hfg x)
  have hZg : 0 < Zg := hZf.trans_le (integral_mono hfi hgi hfg)
  have hp : Measurable fun x => ENNReal.ofReal (f x / Zf) := (hf.div_const _).ennreal_ofReal
  have hq : Measurable fun x => ENNReal.ofReal (g x / Zg) := (hg.div_const _).ennreal_ofReal
  have hq1 : ∫⁻ x, ENNReal.ofReal (g x / Zg) = 1 := by
    rw [← ofReal_integral_eq_lintegral_ofReal (hgi.div_const Zg)
      (ae_of_all _ fun x => div_nonneg (hg0 x) hZg.le), integral_div, div_self hZg.ne',
      ENNReal.ofReal_one]
  have hp1 : ∫⁻ x, ENNReal.ofReal (f x / Zf) = 1 := by
    rw [← ofReal_integral_eq_lintegral_ofReal (hfi.div_const Zf)
      (ae_of_all _ fun x => div_nonneg (hf0 x) hZf.le), integral_div, div_self hZf.ne',
      ENNReal.ofReal_one]
  have henv : ∀ x, ENNReal.ofReal (f x / Zf)
      ≤ ENNReal.ofReal (Zg / Zf) * ENNReal.ofReal (g x / Zg) := by
    intro x
    rw [← ENNReal.ofReal_mul (div_nonneg hZg.le hZf.le)]
    apply ENNReal.ofReal_le_ofReal
    rw [div_mul_div_comm, mul_comm Zg (g x), mul_div_mul_right _ _ hZg.ne']
    exact div_le_div_of_nonneg_right (hfg x) hZf.le
  have hc0 : ENNReal.ofReal (Zg / Zf) ≠ 0 := (ENNReal.ofReal_pos.2 (div_pos hZg hZf)).ne'
  have hcT : ENNReal.ofReal (Zg / Zf) ≠ ⊤ := ENNReal.ofReal_ne_top
  refine ⟨rejectionSampling_conditionalLaw hp hq hq1 hp1 henv hc0 hcT, ?_⟩
  rw [rejectionSampling_acceptProb hp hq hq1 hp1 henv hc0 hcT,
    ← ENNReal.ofReal_inv_of_pos (div_pos hZg hZf), inv_div]

/-- Stat-Lean's multiplicative accept test is Core 05's test: for `u > 0`
and `g(x) > 0`, `u · c · q(x) ≤ p(x)` iff `u · g(x) ≤ f(x)`, i.e.
`log u ≤ log f(x) - log g(x)`. -/
theorem accept_iff {f g : ℝ → ℝ} {Zf Zg u x : ℝ} (hZf : 0 < Zf) (hZg : 0 < Zg) (hu : 0 < u)
    (hgx : 0 < g x) (hfx : 0 < f x) :
    ENNReal.ofReal u * (ENNReal.ofReal (Zg / Zf) * ENNReal.ofReal (g x / Zg))
        ≤ ENNReal.ofReal (f x / Zf) ↔ Real.log u ≤ Real.log (f x) - Real.log (g x) := by
  rw [← ENNReal.ofReal_mul (div_nonneg hZg.le hZf.le), ← ENNReal.ofReal_mul hu.le,
    ENNReal.ofReal_le_ofReal_iff (div_nonneg hfx.le hZf.le)]
  have e : u * (Zg / Zf * (g x / Zg)) = u * g x / Zf := by
    rw [div_mul_div_comm, mul_comm Zg (g x), mul_div_mul_right _ _ hZg.ne', mul_div_assoc]
  rw [e, div_le_div_iff_of_pos_right hZf, le_sub_iff_add_le, ← Real.log_mul hu.ne' hgx.ne',
    Real.log_le_log_iff (mul_pos hu hgx) hfx]

namespace Data

variable (d : Data) {K : ℕ} (a : Fin (K + 1) → ℝ)

theorem measurable_envDensity : Measurable (d.envDensity a) := by
  have hL : Measurable (d.leftFun a) := by
    have e : d.leftFun a = fun ψ =>
        exp (piece (d.V (a 0) - d.dV (a 0) * a 0) (d.dV (a 0)) (d.c + d.sL (a 0) / 2) ψ) :=
      funext fun ψ => by simp only [leftFun, leftEnv_eq_piece]
    rw [e]
    exact (continuous_piece _ _ _).rexp.measurable
  have hR : Measurable (d.rightFun a) := by
    have e : d.rightFun a = fun ψ =>
        exp (piece (d.V (a (Fin.last K)) - d.dV (a (Fin.last K)) * a (Fin.last K)
          + d.D (a (Fin.last K))) (d.dV (a (Fin.last K))) d.c ψ) :=
      funext fun ψ => by simp only [rightFun, rightEnv_eq_piece]
    rw [e]
    exact (continuous_piece _ _ _).rexp.measurable
  have hC : ∀ j : Fin K, Measurable (d.cellFun a j) :=
    fun j => (d.continuous_cellEnv _ _).rexp.measurable
  have hS : Measurable fun ψ => ∑ j, (cellSet a j).indicator (d.cellFun a j) ψ :=
    Finset.measurable_sum _ fun j _ => (hC j).indicator (measurableSet_cellSet a j)
  exact ((hL.indicator measurableSet_Iio).add hS).add (hR.indicator measurableSet_Ici)

/-- **Theorem 2 (exact sampling of the marginal).** Under Assumption A, for
the envelope on any finite grid: conditionally on acceptance the draw has
the marginal density `e^ℓ/Z_ℓ` of `ψ = log τ`, and a candidate is accepted
with probability `Z_ℓ/Z_U`. -/
theorem theorem2 (hA : d.AssumptionA) :
    (ProbabilityTheory.cond
        ((volume.withDensity fun x => ENNReal.ofReal (d.envDensity a x / d.ZU a)).prod
          uniform01)
        (rejectionAccept (fun x => ENNReal.ofReal (exp (d.ell x) / d.Zell))
          (fun x => ENNReal.ofReal (d.envDensity a x / d.ZU a))
          (ENNReal.ofReal (d.ZU a / d.Zell)))).map Prod.fst
      = volume.withDensity (fun x => ENNReal.ofReal (exp (d.ell x) / d.Zell)) ∧
    ((volume.withDensity fun x => ENNReal.ofReal (d.envDensity a x / d.ZU a)).prod uniform01)
        (rejectionAccept (fun x => ENNReal.ofReal (exp (d.ell x) / d.Zell))
          (fun x => ENNReal.ofReal (d.envDensity a x / d.ZU a))
          (ENNReal.ofReal (d.ZU a / d.Zell)))
      = ENNReal.ofReal (d.Zell / d.ZU a) :=
  acceptReject_real (f := fun x => exp (d.ell x)) (g := d.envDensity a)
    d.continuous_ell.rexp.measurable (d.measurable_envDensity a) (fun _ => (exp_pos _).le)
    (d.exp_ell_le_envDensity a) (d.integrable_exp_ell hA) (d.integrable_envDensity a hA)
    (d.Zell_pos hA)

/-- **Theorem 2 with truncation (Section 4).** On any measurable window `W`
of positive length, accept–reject with the envelope restricted to `W` is
exact for the marginal restricted to `W`, and the acceptance probability is
`∫_W e^ℓ / ∫_W q̃`. -/
theorem theorem2_window (hA : d.AssumptionA) {W : Set ℝ} (hW : MeasurableSet W)
    (hWpos : volume W ≠ 0) :
    (ProbabilityTheory.cond ((volume.withDensity fun x =>
          ENNReal.ofReal (W.indicator (d.envDensity a) x
            / ∫ y, W.indicator (d.envDensity a) y)).prod
          uniform01)
        (rejectionAccept
          (fun x => ENNReal.ofReal (W.indicator (fun y => exp (d.ell y)) x
            / ∫ y, W.indicator (fun y => exp (d.ell y)) y))
          (fun x => ENNReal.ofReal (W.indicator (d.envDensity a) x
            / ∫ y, W.indicator (d.envDensity a) y))
          (ENNReal.ofReal ((∫ y, W.indicator (d.envDensity a) y)
            / ∫ y, W.indicator (fun y => exp (d.ell y)) y)))).map Prod.fst
      = volume.withDensity (fun x => ENNReal.ofReal (W.indicator (fun y => exp (d.ell y)) x
          / ∫ y, W.indicator (fun y => exp (d.ell y)) y)) ∧
    ((volume.withDensity fun x =>
          ENNReal.ofReal (W.indicator (d.envDensity a) x
            / ∫ y, W.indicator (d.envDensity a) y)).prod
          uniform01)
        (rejectionAccept
          (fun x => ENNReal.ofReal (W.indicator (fun y => exp (d.ell y)) x
            / ∫ y, W.indicator (fun y => exp (d.ell y)) y))
          (fun x => ENNReal.ofReal (W.indicator (d.envDensity a) x
            / ∫ y, W.indicator (d.envDensity a) y))
          (ENNReal.ofReal ((∫ y, W.indicator (d.envDensity a) y)
            / ∫ y, W.indicator (fun y => exp (d.ell y)) y)))
      = ENNReal.ofReal ((∫ y, W.indicator (fun y => exp (d.ell y)) y)
          / ∫ y, W.indicator (d.envDensity a) y) := by
  have hpos : 0 < ∫ y, W.indicator (fun y => exp (d.ell y)) y := by
    rw [integral_indicator hW]
    have : NeZero (volume.restrict W) := ⟨fun h => hWpos (Measure.restrict_eq_zero.1 h)⟩
    exact integral_exp_pos (d.integrable_exp_ell hA).integrableOn
  exact acceptReject_real (d.continuous_ell.rexp.measurable.indicator hW)
    ((d.measurable_envDensity a).indicator hW)
    (fun x => Set.indicator_nonneg (fun _ _ => (exp_pos _).le) x)
    (fun x => Set.indicator_le_indicator (d.exp_ell_le_envDensity a x))
    ((d.integrable_exp_ell hA).indicator hW) ((d.integrable_envDensity a hA).indicator hW) hpos

end Data

end AcceptReject.IndepNormalGamma
