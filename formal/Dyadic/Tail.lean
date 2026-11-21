import Dyadic.Constants
import Mathlib.Analysis.Complex.ExponentialBounds

namespace Dyadic

noncomputable def delta : ℝ := 1 - 6 / 20000
noncomputable def h₁ : ℝ := 3 / (2*Real.pi) + 14/25
noncomputable def h₀ : ℝ := (14/25)*Real.log (2*Real.pi)
noncomputable def ell : ℝ := Real.log 20000
noncomputable def A₁ : ℝ := (ell^2-ell)/(2*Real.pi*20000)
noncomputable def A₀ : ℝ := ell/(2*Real.pi*20000)
noncomputable def tailCap : ℝ := multiplier*(4/delta)*(h₁*A₁+h₀*A₀)

theorem delta_pos : 0 < delta := by norm_num [delta]
theorem multiplier_pos : 0 < multiplier := by unfold multiplier; positivity
theorem h₁_nonneg : 0 ≤ h₁ := by unfold h₁; positivity
theorem h₀_nonneg : 0 ≤ h₀ := by
  have hp := Real.pi_gt_three
  unfold h₀
  exact mul_nonneg (by norm_num) (Real.log_nonneg (by linarith))

set_option maxHeartbeats 1000000 in
theorem log20000_upper : ell < 9.903487553 := by
  have hp := Real.sum_le_exp_of_nonneg (x := (9.903487553:ℝ)/16) (by norm_num) 14
  have hv := pow_le_pow_left₀ (show 0 ≤ ∑ i ∈ Finset.range 14,
      ((9.903487553:ℝ)/16)^i/(i.factorial:ℝ) by positivity) hp 16
  have he : (Real.exp ((9.903487553:ℝ)/16))^16 = Real.exp 9.903487553 := by
    rw [← Real.exp_nat_mul]; norm_num
  rw [he] at hv
  apply (Real.log_lt_iff_lt_exp (by norm_num : (0:ℝ)<20000)).2
  apply lt_of_lt_of_le _ hv
  norm_num [Finset.sum_range_succ, Nat.factorial]

set_option maxHeartbeats 1000000 in
theorem log2pi_upper : Real.log (2*Real.pi) < 1.837877067 := by
  have hp := Real.sum_le_exp_of_nonneg (x := (1.837877067:ℝ)) (by norm_num) 19
  apply (Real.log_lt_iff_lt_exp (by positivity)).2
  apply lt_of_lt_of_le _ hp
  have hpi := Real.pi_lt_d20
  norm_num [Finset.sum_range_succ, Nat.factorial]
  linarith

theorem tail_numeric : tailCap < 13729818 / 1000000000 := by
  have hp : Real.pi ≠ 0 := Real.pi_ne_zero
  have hc : tailCap = 27 / 199940 * ((3/(2*Real.pi) + 14/25) *
      (ell^2-ell) + (14/25)*Real.log (2*Real.pi)*ell) := by
    unfold tailCap multiplier delta h₁ h₀ A₁ A₀
    field_simp
    ring
  have hpi : (3.1415926535:ℝ) < Real.pi := lt_trans (by norm_num) Real.pi_gt_d20
  have hc1 : (3:ℝ)/(2*Real.pi) ≤ 3/(2*3.1415926535) := by
    apply div_le_div_of_nonneg_left (by norm_num) (by norm_num)
    linarith
  have hl1 : 1 ≤ ell := by
    apply (Real.le_log_iff_exp_le (by norm_num : (0:ℝ) < 20000)).2
    linarith [Real.exp_one_lt_d9]
  have hu := le_of_lt log20000_upper
  have hquad : ell^2-ell ≤ (9.903487553:ℝ)^2-9.903487553 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hu) (show 0 ≤ 9.903487553 + ell - 1 by linarith)]
  have hq0 : 0 ≤ ell^2-ell := by nlinarith [mul_nonneg (sub_nonneg.mpr hl1) (show 0 ≤ ell by linarith)]
  have h1 := mul_le_mul (add_le_add_right hc1 (14/25 : ℝ)) hquad hq0 (by norm_num)
  have h2 := mul_le_mul (le_of_lt log2pi_upper) hu (show 0 ≤ ell by linarith) (by norm_num)
  rw [hc]
  linarith only [h1, h2]

end Dyadic
