import Dyadic.Rows
import Mathlib.NumberTheory.LSeries.RiemannZeta
import Mathlib.NumberTheory.VonMangoldt
import Mathlib.MeasureTheory.Integral.IntervalIntegral.Basic
import Mathlib.Order.LiminfLimsup

open Filter
namespace Dyadic

noncomputable def psi (x : ℝ) : ℝ :=
  ∑ n ∈ Finset.range (⌊x⌋₊+1), ArithmeticFunction.vonMangoldt n

noncomputable def meanSquare (X : ℝ) : ℝ :=
  (∫ t in X..2*X, (psi t-t)^2) / X^2

noncomputable def listHead : List ℝ → ℝ
  | [] => 0
  | z :: ps => listHead ps + 2*weight z^2 +
      4 * weight z * (ps.map (fun t => weight t*triangle z t)).sum

theorem listHead_map (g : Cell → ℝ) (xs : List Cell) :
    listHead (xs.map g) = head g xs := by
  induction xs with
  | nil => rfl
  | cons z xs ih => simp only [List.map_cons, listHead, head, ih, List.map_map, Function.comp_def]

private theorem sum_map_range (f : ℕ → ℝ) (n : ℕ) :
    ((List.range n).map f).sum = ∑ j ∈ Finset.range n, f j := by
  induction n with
  | zero => simp
  | succ n ih => simp [List.range_succ, Finset.sum_range_succ, ih]

theorem listHead_range (v : ℕ → ℝ) (n : ℕ) :
    listHead (((List.range n).map v).reverse) = spectrum v n := by
  induction n with
  | zero => simp [spectrum, listHead]
  | succ n ih =>
    have hlist : ((List.range (n+1)).map v).reverse = v n :: ((List.range n).map v).reverse := by
      simp [List.range_succ]
    have hs : spectrum v (n+1) = spectrum v n + rowValue v n := Finset.sum_range_succ _ _
    rw [hlist, listHead, ih, hs, rowValue, List.map_reverse, List.sum_reverse, List.map_map,
      sum_map_range]
    simp only [Function.comp_apply]
    ring

/-- External analytic input from the explicit formula using the Riemann theorem and the band-limited majorant.
The comparison is with a finite, nonconstant zero sum and an arbitrary error. -/
def WindowReduction (v : ℕ → ℝ) : Prop :=
  RiemannHypothesis → ∀ ε : ℝ, 0 < ε → ∀ᶠ X : ℝ in atTop,
    ∃ n : ℕ, Cut ≤ n ∧ meanSquare X ≤ multiplier * spectrum v n + ε

/-- External zero identification. Values refer to the same indexed spectrum in
the window and in the counting estimates. -/
structure Brackets (v : ℕ → ℝ) (g : Cell → ℝ) : Prop where
  inside : ∀ z ∈ Certificate.rows, Encloses g z
  inOrder : Certificate.rows.map g = (List.range Cut).map v

theorem finiteActual (v : ℕ → ℝ) (g : Cell → ℝ) (hb : Brackets v g) :
    multiplier * spectrum v Cut < 428238013/1000000000 := by
  have he := congrArg (fun l : List ℝ => listHead l.reverse) hb.inOrder
  change listHead ((Certificate.rows.map g).reverse) = listHead (((List.range Cut).map v).reverse) at he
  have hleft : listHead ((Certificate.rows.map g).reverse) = head g Certificate.rows.reverse := by
    rw [← List.map_reverse, listHead_map]
  rw [hleft, listHead_range] at he
  rw [← he]
  exact certified_head g hb.inside

/-- Transfer the finite bound to large X using a proof of the Riemann theorem
and the stated analytic inputs. -/
theorem eventual_of_inputs (v : ℕ → ℝ) (g : Cell → ℝ)
    (win : WindowReduction v) (hb : Brackets v g) (tail : TailInputs v)
    (rh : RiemannHypothesis) :
    ∀ᶠ X : ℝ in atTop, meanSquare X ≤ 4419679 / 10000000 := by
  have e := win rh (1/100000000) (by norm_num)
  filter_upwards [e] with X hx
  obtain ⟨n, hn, h⟩ := hx
  have hw := spectrum_le v tail hn
  have hp := finiteActual v g hb
  linarith [tail_numeric]

theorem meanSquare_nonneg {X : ℝ} (hx : 0 ≤ X) : 0 ≤ meanSquare X := by
  unfold meanSquare
  apply div_nonneg _ (sq_nonneg _)
  exact intervalIntegral.integral_nonneg (by linarith) (fun t _ => sq_nonneg _)

theorem limsup_of_inputs (v : ℕ → ℝ) (g : Cell → ℝ)
    (win : WindowReduction v) (hb : Brackets v g) (tail : TailInputs v)
    (rh : RiemannHypothesis) :
    Filter.limsup meanSquare atTop < 441968 / 1000000 := by
  have low : ∀ᶠ X : ℝ in atTop, 0 ≤ meanSquare X :=
    (eventually_ge_atTop (0:ℝ)).mono (fun _ h => meanSquare_nonneg h)
  have hc : atTop.IsCoboundedUnder (· ≤ ·) meanSquare :=
    Filter.isCoboundedUnder_le_of_eventually_le _ low
  exact lt_of_le_of_lt (Filter.limsup_le_of_le hc (eventual_of_inputs v g win hb tail rh)) (by norm_num)

end Dyadic
