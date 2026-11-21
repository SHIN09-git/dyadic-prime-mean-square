import Dyadic.Transfer
import Dyadic.Window

open Filter MeasureTheory
namespace Dyadic

/-- The real contribution of the conjugate pair ±iγ in S_H. -/
noncomputable def wave (X u g : ℝ) : ℝ :=
  2 * ((1/2:ℝ)*Real.cos (g*(Real.log X+u)) + g*Real.sin (g*(Real.log X+u))) /
    (1/4 + g^2)

noncomputable def energy (v : ℕ → ℝ) (X : ℝ) (n : ℕ) (u : ℝ) : ℝ :=
  (∑ j ∈ Finset.range n, wave X u (v j))^2

theorem energy_nonneg (v : ℕ → ℝ) (X : ℝ) (n : ℕ) (u : ℝ) : 0 ≤ energy v X n u :=
  sq_nonneg _

theorem energy_continuous (v : ℕ → ℝ) (X : ℝ) (n : ℕ) : Continuous (energy v X n) := by
  unfold energy wave
  fun_prop (disch := positivity)

theorem window_continuous : Continuous window := by
  unfold window
  exact continuous_const.mul ((Real.continuous_sinc.comp (by fun_prop)).pow 2)

/-- The truncated explicit formula using the Riemann theorem, in the upper-bound
form required for the fixed dyadic integration interval. -/
def ExplicitInput (v : ℕ → ℝ) : Prop :=
  RiemannHypothesis → ∀ ε : ℝ, 0 < ε → ∀ᶠ X : ℝ in atTop, ∃ n : ℕ, Cut ≤ n ∧
    meanSquare X ≤ (∫ u in 0..Real.log 2, Real.exp (2*u)*energy v X n u) + ε

/-- The remaining full-line Fourier estimate is explicitly typed, with the
actual sinc-squared window and the actual finite trigonometric polynomial. -/
structure FourierInput (v : ℕ → ℝ) : Prop where
  integrable : ∀ X n, Integrable (fun u => window u * energy v X n u)
  gram : ∀ X n, (∫ u : ℝ, window u * energy v X n u) ≤ multiplier * spectrum v n

theorem integral_window_transfer (v : ℕ → ℝ) (X : ℝ) (n : ℕ)
    (band : FourierInput v) :
    (∫ u in 0..Real.log 2, Real.exp (2*u)*energy v X n u) ≤ multiplier*spectrum v n := by
  have h0 : 0 ≤ Real.log 2 := Real.log_nonneg (by norm_num)
  have hc := energy_continuous v X n
  have hce : Continuous (fun u : ℝ => Real.exp (2*u)*energy v X n u) :=
    (Real.continuous_exp.comp (by fun_prop)).mul hc
  have hcw : Continuous (fun u : ℝ => window u*energy v X n u) := window_continuous.mul hc
  have hlocal := intervalIntegral.integral_mono_on (μ := volume) h0
    (hce.intervalIntegrable _ _) (hcw.intervalIntegrable _ _)
    (fun u hu => mul_le_mul_of_nonneg_right (window_majorizes u hu.1 hu.2) (energy_nonneg v X n u))
  apply hlocal.trans
  rw [intervalIntegral.integral_of_le h0]
  exact (setIntegral_le_integral (band.integrable X n)
    (Eventually.of_forall (fun u => mul_nonneg (window_nonneg u) (energy_nonneg v X n u)))).trans (band.gram X n)

theorem reduce_explicit (v : ℕ → ℝ) (expansion : ExplicitInput v)
    (band : FourierInput v) : WindowReduction v := by
  intro rh ε hε
  filter_upwards [expansion rh ε hε] with X hx
  obtain ⟨n, hn, h⟩ := hx
  exact ⟨n, hn, h.trans (add_le_add_right (integral_window_transfer v X n band) _)⟩

/-- Paper statement with every unformalized number-theoretic/Fourier input
exposed. No input assumes the numerical upper bound for the mean square. -/
theorem paper_bound_of_analytic_inputs (v : ℕ → ℝ) (g : Cell → ℝ)
    (expansion : ExplicitInput v) (fourier : FourierInput v)
    (ordinates : Brackets v g) (counts : TailInputs v) (rh : RiemannHypothesis) :
    Filter.limsup meanSquare atTop < 441968/1000000 :=
  limsup_of_inputs v g (reduce_explicit v expansion fourier) ordinates counts rh

end Dyadic
