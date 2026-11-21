import Dyadic.Analytic
import Mathlib.Analysis.SpecialFunctions.ImproperIntegrals

open MeasureTheory
namespace Dyadic

noncomputable def carrier (s p t : ℝ) : ℝ := window t * Real.cos (s*t+p)

/-- An integrable majorant valid on the whole real line. -/
theorem window_decay (t : ℝ) : window t ≤ 13 * (1+t^2)⁻¹ := by
  let y := 3*(t-19/30)
  let z := Real.sinc y
  have hz : z^2 ≤ 1 := by
    have hz' := sq_le_sq.mpr (show |z| ≤ |(1:ℝ)| by simpa [z] using Real.abs_sinc_le_one (x:=y))
    simpa using hz'
  have hyz : y*z = Real.sin y := by
    by_cases h : y = 0
    · simp [z,h]
    · dsimp [z]; rw [Real.sinc_of_ne_zero h]; field_simp
  have hyz2 : (y*z)^2 ≤ 1 := by
    rw [hyz]
    nlinarith [Real.sin_sq_add_cos_sq y, sq_nonneg (Real.cos y)]
  have hquad : 1+t^2 ≤ 2+(2/9:ℝ)*y^2 := by
    dsimp [y]
    nlinarith [sq_nonneg (t-2*(19/30:ℝ))]
  have hscaled := mul_le_mul_of_nonneg_right hquad (sq_nonneg z)
  have hpos : (0:ℝ) < 1+t^2 := by positivity
  rw [← div_eq_mul_inv]
  apply (le_div_iff₀ hpos).2
  change (81/20)*z^2*(1+t^2) ≤ 13
  nlinarith only [hz, hyz2, hscaled]

theorem carrier_integrable (s p : ℝ) : Integrable (carrier s p) := by
  have hdom : Integrable (fun t : ℝ => (13:ℝ)*(1+t^2)⁻¹) :=
    integrable_inv_one_add_sq.const_mul 13
  have hc : Continuous (carrier s p) := by
    unfold carrier
    exact window_continuous.mul (Real.continuous_cos.comp (by fun_prop))
  apply hdom.mono' hc.aestronglyMeasurable
  apply Filter.Eventually.of_forall
  intro t
  rw [Real.norm_eq_abs]
  unfold carrier
  rw [abs_mul, abs_of_nonneg (window_nonneg t)]
  have hh := mul_le_mul_of_nonneg_left (Real.abs_cos_le_one (s*t+p)) (window_nonneg t)
  exact (by simpa using hh : window t * |Real.cos (s*t+p)| ≤ window t).trans (window_decay t)

end Dyadic
