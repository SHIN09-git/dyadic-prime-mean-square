import Dyadic.Constants
import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Convex.SpecificFunctions.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Deriv
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Sinc
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Bounds
import Mathlib.Analysis.Complex.ExponentialBounds

namespace Dyadic

noncomputable def window (t : ℝ) : ℝ :=
  (81/20) * Real.sinc (3*(t-19/30))^2

private theorem lift_nonneg (f d : ℝ → ℝ) (h0 : f 0 = 0)
    (hd : ∀ x, HasDerivAt f (d x) x) (hn : ∀ x, 0 ≤ x → 0 ≤ d x)
    (x : ℝ) (hx : 0 ≤ x) : 0 ≤ f x := by
  have hm : MonotoneOn f (Set.Ici (0:ℝ)) := monotoneOn_of_deriv_nonneg (convex_Ici _)
    (fun a _ => (hd a).continuousAt.continuousWithinAt)
    (fun a _ => (hd a).differentiableAt.differentiableWithinAt)
    (fun a ha => by rw [(hd a).deriv]; exact hn a (interior_subset ha))
  have h := hm (show (0:ℝ) ∈ Set.Ici (0:ℝ) by simp) (show x ∈ Set.Ici (0:ℝ) from hx) hx
  simpa [h0] using h

private noncomputable def poly (y : ℝ) := 1-y^2/6+y^4/120-y^6/5040

private theorem taylor2 (x : ℝ) (_ : 0 ≤ x) : 0 ≤ Real.cos x-1+x^2/2 := by
  linarith [Real.one_sub_sq_div_two_le_cos (x := x)]

private theorem taylor3 (x : ℝ) (hx : 0 ≤ x) : 0 ≤ Real.sin x-x+x^3/6 := by
  apply lift_nonneg (fun x : ℝ => Real.sin x-x+x^3/6) (fun x : ℝ => Real.cos x-1+x^2/2) (by norm_num) _ taylor2 x hx
  intro x
  convert (((Real.hasDerivAt_sin x).sub (hasDerivAt_id (x : ℝ))).add (((hasDerivAt_id (x : ℝ)).pow 3).div_const 6)) using 1
  dsimp
  ring

private theorem taylor4 (x : ℝ) (hx : 0 ≤ x) : 0 ≤ 1-x^2/2+x^4/24-Real.cos x := by
  apply lift_nonneg (fun x : ℝ => 1-x^2/2+x^4/24-Real.cos x) (fun x : ℝ => Real.sin x-x+x^3/6) (by norm_num) _ taylor3 x hx
  intro x
  convert ((((hasDerivAt_const x (1:ℝ)).sub (((hasDerivAt_id (x : ℝ)).pow 2).div_const 2)).add (((hasDerivAt_id (x : ℝ)).pow 4).div_const 24)).sub (Real.hasDerivAt_cos x)) using 1
  dsimp
  ring

private theorem taylor5 (x : ℝ) (hx : 0 ≤ x) : 0 ≤ x-x^3/6+x^5/120-Real.sin x := by
  apply lift_nonneg (fun x : ℝ => x-x^3/6+x^5/120-Real.sin x) (fun x : ℝ => 1-x^2/2+x^4/24-Real.cos x) (by norm_num) _ taylor4 x hx
  intro x
  convert ((((hasDerivAt_id (x : ℝ)).sub (((hasDerivAt_id (x : ℝ)).pow 3).div_const 6)).add (((hasDerivAt_id (x : ℝ)).pow 5).div_const 120)).sub (Real.hasDerivAt_sin x)) using 1
  dsimp
  ring

private theorem taylor6 (x : ℝ) (hx : 0 ≤ x) : 0 ≤ Real.cos x-1+x^2/2-x^4/24+x^6/720 := by
  apply lift_nonneg (fun x : ℝ => Real.cos x-1+x^2/2-x^4/24+x^6/720) (fun x : ℝ => x-x^3/6+x^5/120-Real.sin x) (by norm_num) _ taylor5 x hx
  intro x
  convert (((((Real.hasDerivAt_cos x).sub (hasDerivAt_const x (1:ℝ))).add (((hasDerivAt_id (x : ℝ)).pow 2).div_const 2)).sub (((hasDerivAt_id (x : ℝ)).pow 4).div_const 24)).add (((hasDerivAt_id (x : ℝ)).pow 6).div_const 720)) using 1
  dsimp
  ring

private theorem taylor7 (x : ℝ) (hx : 0 ≤ x) : 0 ≤ Real.sin x-x+x^3/6-x^5/120+x^7/5040 := by
  apply lift_nonneg (fun x : ℝ => Real.sin x-x+x^3/6-x^5/120+x^7/5040) (fun x : ℝ => Real.cos x-1+x^2/2-x^4/24+x^6/720) (by norm_num) _ taylor6 x hx
  intro x
  convert (((((Real.hasDerivAt_sin x).sub (hasDerivAt_id (x : ℝ))).add (((hasDerivAt_id (x : ℝ)).pow 3).div_const 6)).sub (((hasDerivAt_id (x : ℝ)).pow 5).div_const 120)).add (((hasDerivAt_id (x : ℝ)).pow 7).div_const 5040)) using 1
  dsimp
  ring

private theorem sinc_minorant (y : ℝ) : poly y ≤ Real.sinc y := by
  have pos (x : ℝ) (hx : 0 < x) : poly x ≤ Real.sinc x := by
    rw [Real.sinc_of_ne_zero hx.ne']
    apply (le_div_iff₀ hx).2
    unfold poly
    linarith only [taylor7 x hx.le]
  rcases lt_trichotomy y 0 with h | rfl | h
  · have h' := pos (-y) (neg_pos.mpr h)
    rw [Real.sinc_neg] at h'
    unfold poly at *
    convert h' using 1
    ring
  · norm_num [poly, Real.sinc_zero]
  · exact pos y h

private theorem exp_chord (t : ℝ) (h0 : 0 ≤ t) (h1 : t ≤ Real.log 2) :
    Real.exp t ≤ 1+t/(0.6931:ℝ) := by
  have hp : 0 < Real.log 2 := Real.log_pos (by norm_num)
  have h := convexOn_exp.2 (show (0:ℝ) ∈ Set.univ by trivial)
    (show Real.log 2 ∈ Set.univ by trivial)
    (show 0 ≤ 1-t/Real.log 2 from sub_nonneg.mpr ((div_le_one hp).2 h1))
    (show 0 ≤ t/Real.log 2 from div_nonneg h0 hp.le) (by ring)
  have ht : (1-t/Real.log 2)*0+(t/Real.log 2)*(Real.log 2) = t := by
    field_simp
    ring
  simp only [smul_eq_mul, ht, Real.exp_zero, Real.exp_log (by norm_num : (0:ℝ)<2)] at h
  have hc : t/Real.log 2 ≤ t/(0.6931:ℝ) := div_le_div_of_nonneg_left h0
    (by norm_num) (by linarith [Real.log_two_gt_d9])
  linarith

private theorem polynomial_chord (t : ℝ) (h0 : 0 ≤ t) (h1 : t ≤ 0.6932) :
    1+t/(0.6931:ℝ) ≤ 2.0124*poly (3*(t-19/30)) := by
  let u := t/(0.6932:ℝ)
  have hu : 0 ≤ u := div_nonneg h0 (by norm_num)
  have hv : 0 ≤ 1-u := sub_nonneg.mpr ((div_le_one (by norm_num : (0:ℝ)<0.6932)).2 h1)
  have hpoly : 2.0124*poly (3*(t-19/30)) - (1+t/(0.6931:ℝ)) =
      (1917396321/1400000000000 : ℝ) * u^0 * (1-u)^6 +
      (1000784170069480837/1212925000000000000 : ℝ) * u^1 * (1-u)^5 +
      (471559746121954987433/121292500000000000000 : ℝ) * u^2 * (1-u)^4 +
      (50593430005109887146679/7580781250000000000000 : ℝ) * u^3 * (1-u)^3 +
      (36650810605194706572083353/7580781250000000000000000 : ℝ) * u^4 * (1-u)^2 +
      (5963255375896897610525301797/4737988281250000000000000000 : ℝ) * u^5 * (1-u)^1 +
      (3445559180545544809875246371/2368994140625000000000000000000 : ℝ) * u^6 * (1-u)^0 := by
    dsimp [poly,u]
    ring
  apply sub_nonneg.mp
  rw [hpoly]
  positivity

theorem window_majorizes (t : ℝ) (h0 : 0 ≤ t) (h1 : t ≤ Real.log 2) :
    Real.exp (2*t) ≤ window t := by
  have he := exp_chord t h0 h1
  have hp := polynomial_chord t h0 (by linarith [Real.log_two_lt_d9])
  have hs := sinc_minorant (3*(t-19/30))
  have h : Real.exp t ≤ 2.0124 * Real.sinc (3*(t-19/30)) := by linarith
  have hh := mul_le_mul h h (Real.exp_pos t).le ((Real.exp_pos t).le.trans h)
  rw [show 2*t=t+t by ring, Real.exp_add]
  unfold window
  nlinarith only [hh, sq_nonneg (Real.sinc (3*(t-19/30)))]

theorem window_nonneg (t : ℝ) : 0 ≤ window t := by unfold window; positivity

end Dyadic
