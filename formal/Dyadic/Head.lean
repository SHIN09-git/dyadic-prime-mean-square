import Dyadic.Pruning
import Dyadic.Data.All
import Dyadic.Constants
import Mathlib.Analysis.Real.Pi.Bounds
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace Dyadic

noncomputable def weight (x : ℝ) : ℝ := 1 / Real.sqrt (1/4 + x^2)
noncomputable def triangle (x y : ℝ) : ℝ := max 0 (1 - |x-y|/6)

def Encloses (g : Cell → ℝ) (z : Cell) : Prop :=
  (z.lo : ℝ) ≤ Q * g z ∧ Q * g z ≤ (z.lo : ℝ) + 3

private theorem q_pos : (0 : ℝ) < Q := by norm_num [Q]
private theorem s_pos : (0 : ℝ) < S := by norm_num [S]
private theorem b_pos : (0 : ℝ) < B := by norm_num [B,Q]

theorem wt_nonneg (x : ℝ) : 0 ≤ weight x := by unfold weight; positivity

theorem weight_bound {g : Cell → ℝ} {z : Cell} (hw : weightOK z = true)
    (he : Encloses g z) : weight (g z) * S ≤ z.w := by
  have hNat : 4 * S^2 * Q^2 ≤ z.w^2 * (4*z.lo^2+Q^2) := of_decide_eq_true hw
  have hR : (4:ℝ) * (S:ℝ)^2 * (Q:ℝ)^2 ≤ (z.w:ℝ)^2 * (4*(z.lo:ℝ)^2+(Q:ℝ)^2) := by exact_mod_cast hNat
  have hOrd := he.1
  have hx : 0 ≤ (z.lo : ℝ) := by positivity
  have hs : (z.lo : ℝ)^2 ≤ ((Q:ℝ) * g z)^2 := by
    nlinarith [mul_nonneg (sub_nonneg.mpr hOrd) (show 0 ≤ (Q:ℝ)*g z+z.lo by linarith)]
  have hm := mul_le_mul_of_nonneg_left hs (show 0 ≤ 4*(z.w:ℝ)^2 by positivity)
  have hsq : (S:ℝ)^2 ≤ (z.w:ℝ)^2 * (1/4 + (g z)^2) := by
    apply le_of_mul_le_mul_right (a := (4:ℝ)*(Q:ℝ)^2) _ (mul_pos (by norm_num) (sq_pos_of_pos q_pos))
    nlinarith only [hm, hR]
  have hsqrt := Real.sq_sqrt (show 0 ≤ (1:ℝ)/4 + (g z)^2 by positivity)
  have nh : 0 ≤ (z.w:ℝ) * Real.sqrt (1/4+(g z)^2) := by positivity
  have hs' : (S:ℝ) ≤ (z.w:ℝ) * Real.sqrt (1/4+(g z)^2) := by
    apply le_of_sq_le_sq _ nh
    rw [mul_pow, hsqrt]
    exact hsq
  unfold weight
  rw [one_div, inv_mul_eq_div]
  exact (div_le_iff₀ (Real.sqrt_pos.mpr (by positivity))).2 hs'

theorem triangle_bound {g : Cell → ℝ} {p z : Cell}
    (hp : Encloses g p) (hz : Encloses g z) :
    triangle (g z) (g p) * B ≤ (B+p.lo+3-z.lo : Nat) := by
  have hn : B+p.lo+3 ≤ (B+p.lo+3-z.lo) + z.lo := by omega
  have h : (B:ℝ)+p.lo+3 ≤ ((B+p.lo+3-z.lo : Nat):ℝ) + z.lo := by exact_mod_cast hn
  have hδ : g z - g p ≤ |g z-g p| := le_abs_self _
  have lo := hz.1
  have up := hp.2
  have k : (B:ℝ) = 6 * (Q:ℝ) := by norm_num [B,Q]
  have hl := mul_le_mul_of_nonneg_left hδ (le_of_lt q_pos)
  unfold triangle
  rw [max_mul_of_nonneg _ _ (le_of_lt b_pos), zero_mul, max_le_iff]
  refine ⟨by positivity, ?_⟩
  rw [k] at h ⊢
  linarith

/-- Contribution from positive ordinates and their reflected negative ordinates,
with the diagonal included twice. Rows are stored in descending order here. -/
noncomputable def head (g : Cell → ℝ) : List Cell → ℝ
  | [] => 0
  | z :: ps => head g ps + 2 * weight (g z)^2 +
      4 * weight (g z) * (ps.map (fun p => weight (g p)*triangle (g z) (g p))).sum

private theorem off_bound (g : Cell → ℝ) (z : Cell) (ps : List Cell)
    (hz : Encloses g z) (hs : ∀ p ∈ ps, weightOK p = true ∧ Encloses g p) :
    (ps.map (fun p => weight (g p)*triangle (g z) (g p))).sum * ((S:ℝ)*B) ≤
      ((ps.map (fun p => units p z)).sum : Nat) := by
  induction ps with
  | nil => simp
  | cons p ps ih =>
    have hp := hs p (by simp)
    have hrest := ih (fun t ht => hs t (List.mem_cons_of_mem _ ht))
    have hpw := weight_bound hp.1 hp.2
    have hpt := triangle_bound hp.2 hz
    have htr : 0 ≤ triangle (g z) (g p) * B :=
      mul_nonneg (le_max_left _ _) (le_of_lt b_pos)
    have hprod := mul_le_mul hpw hpt htr (Nat.cast_nonneg p.w)
    simp only [List.map_cons, List.sum_cons, Nat.cast_add, units, Nat.cast_mul] at hrest ⊢
    nlinarith only [hrest, hprod]

theorem head_bound (g : Cell → ℝ) (ps : List Cell)
    (hs : ∀ p ∈ ps, weightOK p = true ∧ Encloses g p) :
    head g ps * ((B:ℝ)*(S:ℝ)^2) ≤ (fullMass ps : ℝ) := by
  induction ps with
  | nil => simp [head, fullMass]
  | cons z ps ih =>
    have h := hs z (by simp)
    have rest := fun p (hp : p ∈ ps) => hs p (List.mem_cons_of_mem _ hp)
    have hind := ih rest
    have hw := weight_bound h.1 h.2
    have hoff := off_bound g z ps h.2 rest
    have hn : 0 ≤ (ps.map (fun p => weight (g p)*triangle (g z) (g p))).sum := by
      apply List.sum_nonneg
      intro x hx
      obtain ⟨p, _, rfl⟩ := List.mem_map.mp hx
      exact mul_nonneg (wt_nonneg _) (le_max_left _ _)
    have hdiag := mul_le_mul hw hw
      (mul_nonneg (wt_nonneg _) (le_of_lt s_pos)) (Nat.cast_nonneg z.w)
    have hd := mul_le_mul_of_nonneg_left hdiag (le_of_lt b_pos)
    have hc := mul_le_mul hw hoff (mul_nonneg hn (mul_nonneg (le_of_lt s_pos) (le_of_lt b_pos)))
      (Nat.cast_nonneg z.w)
    simp only [head, fullMass, Nat.cast_add, Nat.cast_mul, Nat.cast_pow, Nat.cast_ofNat]
    nlinarith only [hind, hd, hc]

theorem certified_head (g : Cell → ℝ) (he : ∀ z ∈ Certificate.rows, Encloses g z) :
    multiplier * head g Certificate.rows.reverse < 428238013 / 1000000000 := by
  have hi := (scan_sound Certificate.rows initial [] initial_invariant
    (Certificate.checked ▸ Certificate.valid)).2
  rw [Certificate.checked, List.append_nil] at hi
  have hr := head_bound g Certificate.rows.reverse (fun z hz =>
    ⟨hi.weights z hz, he z (List.mem_reverse.mp hz)⟩)
  rw [← hi.mass] at hr
  have hd : multiplier < 42411500824 / 10000000000 := by
    unfold multiplier
    linarith [Real.pi_lt_d20]
  have dpos : 0 ≤ multiplier := by unfold multiplier; positivity
  have sc : 0 < (B:ℝ)*(S:ℝ)^2 := mul_pos b_pos (sq_pos_of_pos s_pos)
  have den := (le_div_iff₀ sc).2 hr
  have hc := mul_le_mul_of_nonneg_left den dpos
  have npos : (0:ℝ) < Certificate.finalState.mass := by rw [Certificate.mass]; norm_num
  have hv := mul_lt_mul_of_pos_right hd (div_pos npos sc)
  apply lt_of_le_of_lt hc (lt_trans hv ?_)
  rw [Certificate.mass]
  norm_num [B,Q,S]

end Dyadic
