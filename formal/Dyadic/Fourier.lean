import Dyadic.Analytic
import Dyadic.WindowL1
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Arctan

open MeasureTheory
namespace Dyadic

noncomputable def phase (X g : ℝ) : ℝ := g*Real.log X - Real.arctan (2*g)

/-- The scalar Fourier identity for the window, independent of the zero ordinates and X. -/
structure ScalarFourier : Prop where
  value : ∀ s p, (∫ t : ℝ, carrier s p t) =
    multiplier * triangle s 0 * Real.cos ((19/30)*s+p)

theorem wave_polar (X t g : ℝ) :
    wave X t g = 2*weight g*Real.cos (g*t+phase X g) := by
  have ha : 0 < (1:ℝ)/4+g^2 := by positivity
  have hp : 0 < Real.sqrt ((1:ℝ)/4+g^2) := Real.sqrt_pos.mpr ha
  have hs : Real.sqrt (1+(2*g)^2) = 2*Real.sqrt ((1:ℝ)/4+g^2) := by
    rw [show (1:ℝ)+(2*g)^2 = (2:ℝ)^2*(1/4+g^2) by ring,
      Real.sqrt_mul (by norm_num), Real.sqrt_sq (by norm_num : (0:ℝ) ≤ 2)]
  unfold wave weight phase
  rw [show g*t + (g*Real.log X-Real.arctan (2*g)) = g*(Real.log X+t)-Real.arctan (2*g) by ring,
    Real.cos_sub, Real.cos_arctan, Real.sin_arctan, hs]
  field_simp [hp.ne',ha.ne']
  rw [Real.sq_sqrt (show (0:ℝ) ≤ (1+g^2*4)/4 by positivity)]
  ring

noncomputable def pairWave (X a b t : ℝ) := window t * wave X t a * wave X t b

theorem pair_decompose (X a b : ℝ) :
    pairWave X a b = fun t => (2*weight a*weight b) *
      (carrier (a-b) (phase X a-phase X b) t + carrier (a+b) (phase X a+phase X b) t) := by
  funext t
  unfold pairWave carrier
  rw [wave_polar X t a, wave_polar X t b,
    show (a-b)*t+(phase X a-phase X b) = (a*t+phase X a)-(b*t+phase X b) by ring,
    show (a+b)*t+(phase X a+phase X b) = (a*t+phase X a)+(b*t+phase X b) by ring,
    Real.cos_sub (a*t+phase X a) (b*t+phase X b),
    Real.cos_add (a*t+phase X a) (b*t+phase X b)]
  ring

theorem pair_integrable (X a b : ℝ) : Integrable (pairWave X a b) := by
  rw [pair_decompose]
  exact ((carrier_integrable _ _).add (carrier_integrable _ _)).const_mul _

theorem pair_integral_le (kernel : ScalarFourier) (X a b : ℝ) (ha : 3 ≤ a) (hb : 3 ≤ b) :
    (∫ t : ℝ, pairWave X a b t) ≤ 2*multiplier*weight a*weight b*triangle a b := by
  have hz : triangle (a+b) 0 = 0 := by
    unfold triangle
    rw [sub_zero, abs_of_nonneg (by linarith), max_eq_left (by linarith)]
  have hd : triangle (a-b) 0 = triangle a b := by simp [triangle]
  rw [pair_decompose, integral_const_mul, integral_add (carrier_integrable _ _) (carrier_integrable _ _),
    kernel.value, kernel.value, hz, hd]
  have hh := Real.cos_le_one ((19/30)*(a-b)+(phase X a-phase X b))
  have nonneg : 0 ≤ (2*multiplier*weight a*weight b*triangle a b) :=
    mul_nonneg (mul_nonneg (mul_nonneg (mul_nonneg (by norm_num) multiplier_pos.le)
      (wt_nonneg _)) (wt_nonneg _)) (triangle_nonneg _ _)
  nlinarith only [mul_nonneg nonneg (sub_nonneg.mpr hh)]

private noncomputable def weightedEnergy (v : ℕ → ℝ) (X : ℝ) (n : ℕ) (t : ℝ) :=
  window t*energy v X n t

private theorem split_energy (v : ℕ → ℝ) (X : ℝ) (n : ℕ) :
    weightedEnergy v X (n+1) = fun t => weightedEnergy v X n t +
      pairWave X (v n) (v n) t + 2*(∑ j ∈ Finset.range n, pairWave X (v n) (v j) t) := by
  funext t
  unfold weightedEnergy energy pairWave
  rw [Finset.sum_range_succ, ← Finset.mul_sum]
  ring

theorem fourier_of_scalar (kernel : ScalarFourier) (v : ℕ → ℝ) (lower : ∀ j, 3 ≤ v j) :
    FourierInput v := by
  have aux (X : ℝ) (n : ℕ) : Integrable (weightedEnergy v X n) ∧
      (∫ t : ℝ, weightedEnergy v X n t) ≤ multiplier*spectrum v n := by
    induction n with
    | zero =>
      have hz : weightedEnergy v X 0 = fun _ => (0:ℝ) := by funext t; simp [weightedEnergy, energy]
      rw [hz]
      simp [spectrum]
    | succ n ih =>
      let d := pairWave X (v n) (v n)
      let f := fun j : ℕ => pairWave X (v n) (v j)
      have di : Integrable d := pair_integrable _ _ _
      have fi : ∀ j ∈ Finset.range n, Integrable (f j) := fun _ _ => pair_integrable _ _ _
      have si : Integrable (fun t => ∑ j ∈ Finset.range n, f j t) := integrable_finset_sum _ fi
      rw [split_energy]
      refine ⟨(ih.1.add di).add (si.const_mul 2), ?_⟩
      change (∫ t : ℝ, weightedEnergy v X n t + d t + 2*(∑ j ∈ Finset.range n, f j t)) ≤ _
      have hi1 : Integrable (fun t => weightedEnergy v X n t + d t) := ih.1.add di
      have hi2 : Integrable (fun t => (2:ℝ)*(∑ j ∈ Finset.range n, f j t)) := si.const_mul 2
      rw [integral_add hi1 hi2, integral_add ih.1 di,
        integral_const_mul, integral_finset_sum _ fi]
      have hd : (∫ t : ℝ, d t) ≤ 2*multiplier*(weight (v n))^2 := by
        have ht := pair_integral_le kernel X (v n) (v n) (lower n) (lower n)
        rw [triangle_diag] at ht
        exact ht.trans_eq (by ring)
      have hs : (∑ j ∈ Finset.range n, ∫ t : ℝ, f j t) ≤
          (2*multiplier*weight (v n)) * ∑ j ∈ Finset.range n, weight (v j)*triangle (v n) (v j) := by
        rw [Finset.mul_sum]
        apply Finset.sum_le_sum
        intro j _
        calc
          _ ≤ _ := pair_integral_le kernel X (v n) (v j) (lower n) (lower j)
          _ = _ := by ring
      have inc : spectrum v (n+1) = spectrum v n + rowValue v n := Finset.sum_range_succ _ _
      rw [inc]
      unfold rowValue
      linarith only [ih.2, hd, hs]
  exact ⟨fun X n => (aux X n).1, fun X n => (aux X n).2⟩

end Dyadic
