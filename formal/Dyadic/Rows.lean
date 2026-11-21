import Dyadic.Tail
import Dyadic.Head
import Mathlib.Algebra.BigOperators.Intervals
import Mathlib.Algebra.BigOperators.Group.List.Basic

namespace Dyadic

noncomputable def rowValue (v : ℕ → ℝ) (k : ℕ) : ℝ :=
  2 * weight (v k)^2 + 4 * weight (v k) *
    ∑ j ∈ Finset.range k, weight (v j) * triangle (v k) (v j)

noncomputable def spectrum (v : ℕ → ℝ) (n : ℕ) : ℝ :=
  ∑ k ∈ Finset.range n, rowValue v k

theorem triangle_nonneg (a b : ℝ) : 0 ≤ triangle a b := le_max_left _ _
@[simp] theorem triangle_diag (a : ℝ) : triangle a a = 1 := by norm_num [triangle]

theorem weight_times_self {x : ℝ} (_hx : 0 ≤ x) : weight x * x ≤ 1 := by
  have h : x ≤ Real.sqrt (1/4+x^2) := by
    apply le_of_sq_le_sq _ (Real.sqrt_nonneg _)
    rw [Real.sq_sqrt (by positivity)]
    linarith
  unfold weight
  rw [one_div, inv_mul_eq_div, div_le_one (Real.sqrt_pos.mpr (by positivity))]
  exact h

theorem pair_tail_bound {v u : ℝ} (hv : 20000 < v) :
    weight v * weight u * triangle v u ≤ (1/(delta*v^2)) * triangle v u := by
  by_cases h : 1-|v-u|/6 ≤ 0
  · simp [triangle, max_eq_left h]
  have hu : delta*v ≤ u := by
    have hab := le_abs_self (v-u)
    unfold delta
    linarith
  have hv0 : 0 < v := by linarith
  have hu0 : 0 ≤ u := le_trans (mul_nonneg delta_pos.le hv0.le) hu
  have hwu := le_trans (mul_le_mul_of_nonneg_left hu (wt_nonneg u)) (weight_times_self hu0)
  have hwv := weight_times_self hv0.le
  apply mul_le_mul_of_nonneg_right _ (triangle_nonneg _ _)
  apply (le_div_iff₀ (mul_pos delta_pos (sq_pos_of_pos hv0))).2
  have hm := mul_le_mul hwv hwu (mul_nonneg (wt_nonneg u) (mul_nonneg delta_pos.le hv0.le)) (by norm_num)
  nlinarith only [hm]

/-- A high row includes all earlier ordinates, including those below the cutoff. -/
theorem row_tail_bound (v : ℕ → ℝ) (k : ℕ) (hv : 20000 < v k)
    (localCount : (∑ j ∈ Finset.range (k+1), triangle (v k) (v j)) ≤
      h₁ * Real.log (v k / (2*Real.pi)) + h₀) :
    rowValue v k ≤ (4/delta) *
      (h₁*(Real.log (v k/(2*Real.pi))/(v k)^2) + h₀*(1/(v k)^2)) := by
  let d := 1 / (delta * (v k)^2)
  have hd : 0 ≤ d := by dsimp [d]; exact div_nonneg zero_le_one (mul_nonneg delta_pos.le (sq_nonneg _))
  have hpair : ∀ j, weight (v k) * (weight (v j) * triangle (v k) (v j)) ≤ d * triangle (v k) (v j) := by
    intro j
    calc
      _ = (weight (v k) * weight (v j)) * triangle (v k) (v j) := by ring
      _ ≤ _ := pair_tail_bound (u := v j) hv
  have hdiag : weight (v k)^2 ≤ d := by
    simpa [pow_two] using hpair k
  have hs := Finset.sum_le_sum (s := Finset.range k) (fun j _ => hpair j)
  rw [← Finset.mul_sum, ← Finset.mul_sum] at hs
  have ht := mul_le_mul_of_nonneg_left localCount hd
  rw [Finset.sum_range_succ, triangle_diag] at ht
  have hw := sq_nonneg (weight (v k))
  have hrow : rowValue v k ≤ 4*d*(h₁*Real.log (v k/(2*Real.pi))+h₀) := by
    unfold rowValue
    nlinarith only [hw, hdiag, hs, ht]
  apply le_trans hrow
  apply le_of_eq
  dsimp [d]
  have hn : v k ≠ 0 := by linarith
  field_simp [ne_of_gt delta_pos, hn]

abbrev Cut : ℕ := 22491

/-- Three explicit number-theoretic estimates, in finite-prefix form. -/
structure TailInputs (v : ℕ → ℝ) : Prop where
  high : ∀ k, Cut ≤ k → 20000 < v k
  localCount : ∀ k, Cut ≤ k →
    (∑ j ∈ Finset.range (k+1), triangle (v k) (v j)) ≤
      h₁ * Real.log (v k / (2*Real.pi)) + h₀
  logMoment : ∀ n, Cut ≤ n →
    (∑ k ∈ Finset.Ico Cut n, Real.log (v k/(2*Real.pi))/(v k)^2) ≤ A₁
  plainMoment : ∀ n, Cut ≤ n →
    (∑ k ∈ Finset.Ico Cut n, 1/(v k)^2) ≤ A₀

theorem spectrum_le (v : ℕ → ℝ) (ht : TailInputs v) {n : ℕ} (hn : Cut ≤ n) :
    multiplier * spectrum v n ≤ multiplier * spectrum v Cut + tailCap := by
  have hrow := Finset.sum_le_sum (s := Finset.Ico Cut n) (fun k hk =>
    row_tail_bound v k (ht.high k (Finset.mem_Ico.mp hk).1) (ht.localCount k (Finset.mem_Ico.mp hk).1))
  rw [← Finset.mul_sum, Finset.sum_add_distrib, ← Finset.mul_sum, ← Finset.mul_sum] at hrow
  have hc := add_le_add (mul_le_mul_of_nonneg_left (ht.logMoment n hn) h₁_nonneg)
    (mul_le_mul_of_nonneg_left (ht.plainMoment n hn) h₀_nonneg)
  have hrem := hrow.trans (mul_le_mul_of_nonneg_left hc (div_nonneg (by norm_num) delta_pos.le))
  have hsplit : spectrum v Cut + (∑ k ∈ Finset.Ico Cut n, rowValue v k) = spectrum v n :=
    Finset.sum_range_add_sum_Ico _ hn
  have hfinal : multiplier * (∑ k ∈ Finset.Ico Cut n, rowValue v k) ≤ tailCap := by
    apply (mul_le_mul_of_nonneg_left hrem multiplier_pos.le).trans_eq
    unfold tailCap
    ring
  calc
    _ = multiplier * (spectrum v Cut + ∑ k ∈ Finset.Ico Cut n, rowValue v k) :=
      congrArg (fun x : ℝ => multiplier*x) hsplit.symm
    _ = multiplier * spectrum v Cut + multiplier * (∑ k ∈ Finset.Ico Cut n, rowValue v k) :=
      by ring
    _ ≤ _ := by linarith only [hfinal]

end Dyadic
