import Dyadic.Rows
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.MeasureTheory.Integral.Bochner.Set

open Set MeasureTheory
namespace Dyadic

noncomputable def layer (d : ℝ) : ℝ → ℝ := (Ioc d 6).indicator (fun _ => 1)

noncomputable def countLayer (v : ℕ → ℝ) (k : ℕ) (r : ℝ) : ℝ :=
  ∑ j ∈ Finset.range (k+1), layer (v k-v j) r

noncomputable def countingMain (v : ℝ) : ℝ :=
  v/(2*Real.pi)*(Real.log (v/(2*Real.pi))-1)+7/8

theorem layer_int (d : ℝ) : IntervalIntegrable (layer d) volume 0 6 := by
  apply (intervalIntegrable_iff_integrableOn_Ioc_of_le (by norm_num : (0:ℝ) ≤ 6)).2
  exact (integrableOn_const (s := Ioc (0:ℝ) 6) (C := (1:ℝ)) (by simp)).indicator measurableSet_Ioc

theorem layer_area (d : ℝ) (hd : 0 ≤ d) :
    (∫ r in (0:ℝ)..6, layer d r) = max (6-d) 0 := by
  rw [intervalIntegral.integral_of_le (by norm_num), layer,
    setIntegral_indicator measurableSet_Ioc, inter_eq_right.mpr (Ioc_subset_Ioc hd le_rfl),
    setIntegral_const]
  simp [measureReal_def, Real.volume_Ioc, ENNReal.toReal_ofReal', smul_eq_mul]

theorem layer_eq_triangle (v u : ℝ) (hu : u ≤ v) :
    (∫ r in (0:ℝ)..6, layer (v-u) r) = 6*triangle v u := by
  rw [layer_area _ (sub_nonneg.mpr hu)]
  unfold triangle
  rw [abs_of_nonneg (sub_nonneg.mpr hu)]
  by_cases h : v-u ≤ 6
  · rw [max_eq_left (by linarith), max_eq_right (by linarith)]; ring
  · rw [max_eq_right (by linarith), max_eq_left (by linarith)]; ring

theorem count_area (v : ℕ → ℝ) (k : ℕ) (mono : Monotone v) :
    (∫ r in (0:ℝ)..6, countLayer v k r) =
    6 * ∑ j ∈ Finset.range (k+1), triangle (v k) (v j) := by
  unfold countLayer
  rw [intervalIntegral.integral_finset_sum (fun j _ => layer_int (v k-v j)), Finset.mul_sum]
  apply Finset.sum_congr rfl
  intro j hj
  exact layer_eq_triangle _ _ (mono (Nat.le_of_lt_succ (Finset.mem_range.mp hj)))

/-- Secant estimate without a derivative convention at a jump of the count. -/
theorem counting_gap {u v : ℝ} (hu : 0 < u) (hv : 0 < v) :
    countingMain v - countingMain u ≤ ((v-u)/(2*Real.pi))*Real.log (v/(2*Real.pi)) := by
  have hp : 0 < 2*Real.pi := by positivity
  have hi := Real.log_le_sub_one_of_pos (div_pos hv hu)
  rw [Real.log_div hv.ne' hu.ne'] at hi
  have h := mul_le_mul_of_nonneg_right hi hu.le
  have hh : (v/u-1)*u = v-u := by field_simp
  rw [hh] at h
  unfold countingMain
  rw [Real.log_div hv.ne' hp.ne', Real.log_div hu.ne' hp.ne']
  apply le_of_mul_le_mul_right (a := 2*Real.pi) _ hp
  field_simp
  nlinarith only [h]

/-- The actual prefix count under the step integrand may omit later occurrences
at the same ordinate, so an upper inequality is all the proof uses. -/
structure CountData (v : ℕ → ℝ) (N : ℝ → ℝ) : Prop where
  sorted : Monotone v
  high : ∀ k, Cut ≤ k → 20000 < v k
  count : ∀ k, Cut ≤ k → ∀ r ∈ Icc (0:ℝ) 6, countLayer v k r ≤ N (v k)-N (v k-r)
  error : ∀ x, 2*Real.pi ≤ x → |N x-countingMain x| ≤ (7/25)*Real.log x
  logMoment : ∀ n, Cut ≤ n →
    (∑ k ∈ Finset.Ico Cut n, Real.log (v k/(2*Real.pi))/(v k)^2) ≤ A₁
  plainMoment : ∀ n, Cut ≤ n → (∑ k ∈ Finset.Ico Cut n, 1/(v k)^2) ≤ A₀

theorem raw_local (v : ℕ → ℝ) (N : ℝ → ℝ) (ht : CountData v N)
    (k : ℕ) (hk : Cut ≤ k) (r : ℝ) (hr : r ∈ Icc (0:ℝ) 6) :
    countLayer v k r ≤ r*(Real.log (v k/(2*Real.pi))/(2*Real.pi)) + (14/25)*Real.log (v k) := by
  have hv := ht.high k hk
  obtain ⟨hr0,hr6⟩ := hr
  have hpi := Real.pi_lt_four
  have h2 : 2*Real.pi ≤ v k-r := by linarith
  have hp : 0 < v k-r := by linarith
  have hm := Real.log_le_log hp (show v k-r ≤ v k by linarith)
  have hA := (abs_le.mp (ht.error (v k) (by linarith))).2
  have hB := (abs_le.mp (ht.error (v k-r) h2)).1
  have gap := counting_gap (u := v k-r) (v := v k) hp (by linarith)
  have eqterm : (v k-(v k-r))/(2*Real.pi)*Real.log (v k/(2*Real.pi)) =
      r*(Real.log (v k/(2*Real.pi))/(2*Real.pi)) := by ring
  rw [eqterm] at gap
  have h := ht.count k hk r ⟨hr0,hr6⟩
  linarith only [h,hA,hB,gap,hm]

private theorem affine_integral (a b : ℝ) :
    (∫ r in (0:ℝ)..6, r*a+b) = 18*a+6*b := by
  have h1 : IntervalIntegrable (fun r : ℝ => r*a) volume 0 6 :=
    (continuous_id.mul continuous_const).intervalIntegrable _ _
  have h2 : IntervalIntegrable (fun _ : ℝ => b) volume 0 6 := continuous_const.intervalIntegrable _ _
  rw [intervalIntegral.integral_add h1 h2, intervalIntegral.integral_mul_const,
    integral_id, intervalIntegral.integral_const, smul_eq_mul]
  norm_num

private theorem count_integrable (v : ℕ → ℝ) (k : ℕ) :
    IntervalIntegrable (countLayer v k) volume 0 6 := by
  have he : countLayer v k = ∑ j ∈ Finset.range (k+1), layer (v k-v j) := by
    funext r
    simp [countLayer, Finset.sum_apply]
  rw [he]
  exact IntervalIntegrable.sum (Finset.range (k+1)) (f := fun j => layer (v k-v j))
    (fun j _ => layer_int (v k-v j))

private theorem average_raw (v : ℕ → ℝ) (N : ℝ → ℝ) (ht : CountData v N)
    (k : ℕ) (hk : Cut ≤ k) :
    6 * (∑ j ∈ Finset.range (k+1), triangle (v k) (v j)) ≤
      18*(Real.log (v k/(2*Real.pi))/(2*Real.pi)) + 6*((14/25)*Real.log (v k)) := by
  let a : ℝ := Real.log (v k/(2*Real.pi))/(2*Real.pi)
  let b : ℝ := (14/25)*Real.log (v k)
  have hi := count_integrable v k
  have hb : IntervalIntegrable (fun r : ℝ => r*a+b) volume 0 6 :=
    ((continuous_id.mul continuous_const).add continuous_const).intervalIntegrable _ _
  calc
    _ = (∫ r in (0:ℝ)..6, countLayer v k r) := (count_area v k ht.sorted).symm
    _ ≤ (∫ r in (0:ℝ)..6, r*a+b) := intervalIntegral.integral_mono_on
      (by norm_num : (0:ℝ) ≤ 6) hi hb (fun r hr => raw_local v N ht k hk r hr)
    _ = _ := affine_integral a b

theorem makeTailInputs (v : ℕ → ℝ) (N : ℝ → ℝ) (ht : CountData v N) : TailInputs v := by
  refine ⟨ht.high, ?_, ht.logMoment, ht.plainMoment⟩
  intro k hk
  have hv : v k ≠ 0 := ne_of_gt (lt_trans (by norm_num : (0:ℝ)<20000) (ht.high k hk))
  have hp : (2*Real.pi) ≠ 0 := ne_of_gt (by positivity)
  have hlog : Real.log (v k) = Real.log (v k/(2*Real.pi)) + Real.log (2*Real.pi) := by
    rw [Real.log_div hv hp]; ring
  have eqv : 18*(Real.log (v k/(2*Real.pi))/(2*Real.pi)) + 6*((14/25)*Real.log (v k)) =
      6*(h₁*Real.log (v k/(2*Real.pi)) + h₀) := by
    rw [hlog]; unfold h₁ h₀; ring
  exact le_of_mul_le_mul_left ((average_raw v N ht k hk).trans_eq eqv) (by norm_num : (0:ℝ)<6)

end Dyadic
