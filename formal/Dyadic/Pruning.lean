import Dyadic.Exact

namespace Dyadic

/-- Filtering at the current row only discards zero integer contributions. -/
theorem off_filter (z : Cell) (past : List Cell) :
    ((past.filter (fun p => near p z)).map (fun p => units p z)).sum =
      (past.map (fun p => units p z)).sum := by
  induction past with
  | nil => rfl
  | cons p ps ih =>
    by_cases h : z.lo < B + p.lo + 3
    · simp [near, h] at ih ⊢
      exact ih
    · have hz : B + p.lo + 3 - z.lo = 0 := Nat.sub_eq_zero_of_le (Nat.le_of_not_gt h)
      simp [near, h, units, hz] at ih ⊢
      exact ih

def liveAt (past : List Cell) (l : Nat) : List Cell :=
  past.filter (fun p => decide (l < B + p.lo + 3))

theorem prune_again (past : List Cell) (a b : Nat) (h : a ≤ b) :
    liveAt (liveAt past a) b = liveAt past b := by
  induction past with
  | nil => rfl
  | cons p ps ih =>
    by_cases hb : b < B + p.lo + 3
    · have ha : a < B + p.lo + 3 := Nat.lt_of_le_of_lt h hb
      simp [liveAt, hb, ha] at ih ⊢
      exact ih
    · by_cases ha : a < B + p.lo + 3 <;> simp [liveAt, hb, ha] at ih ⊢ <;> exact ih

structure Invariant (s : State) (past : List Cell) : Prop where
  active : s.active = liveAt past s.last
  mass : s.mass = fullMass past
  weights : ∀ z ∈ past, weightOK z = true
  count : s.count = past.length

theorem initial_invariant : Invariant initial [] := by
  constructor <;> simp [initial, liveAt, fullMass]

theorem step_invariant {s : State} {past : List Cell} {z : Cell}
    (hi : Invariant s past) (ok : (step s z).valid = true) :
    Invariant (step s z) (z :: past) := by
  have checks : s.valid = true ∧ s.last + 3 < z.lo ∧ weightOK z = true := by
    simpa [step, Bool.and_eq_true, and_assoc] using ok
  have hle : s.last ≤ z.lo := by omega
  have keep : s.active.filter (fun p => near p z) = liveAt past z.lo := by
    change liveAt s.active z.lo = _
    rw [hi.active, prune_again _ _ _ hle]
  constructor
  · change z :: s.active.filter (fun p => near p z) = liveAt (z :: past) z.lo
    rw [keep]
    have hh : z.lo < B + z.lo + 3 := by omega
    simp [liveAt, hh]
  · change s.mass + _ + 4 * z.w * _ = _
    rw [hi.mass, keep]
    exact congrArg (fun t => fullMass past + 2 * B * z.w ^ 2 + 4 * z.w * t)
      (off_filter z past)
  · intro p hp
    rcases List.mem_cons.mp hp with rfl | hp
    · exact checks.2.2
    · exact hi.weights p hp
  · change s.count + 1 = past.length + 1
    rw [hi.count]

theorem scan_sound (rows : List Cell) (s : State) (past : List Cell)
    (hi : Invariant s past) (ok : (scan s rows).valid = true) :
    s.valid = true ∧ Invariant (scan s rows) (rows.reverse ++ past) := by
  induction rows generalizing s past with
  | nil => simpa [scan] using And.intro ok hi
  | cons z zs ih =>
    change (scan (step s z) zs).valid = true at ok
    have preserved : ∀ (start : State) (xs : List Cell),
        (scan start xs).valid = true → start.valid = true := by
      intro a xs
      induction xs generalizing a with
      | nil => exact fun h => h
      | cons x xs jh =>
        intro h
        have h' := jh (a := step a x) h
        simp [step, Bool.and_eq_true] at h'
        exact h'.1.1
    have h1 := preserved (step s z) zs ok
    have h2 := ih (step s z) (z :: past) (step_invariant hi h1) ok
    refine ⟨preserved s (z :: zs) ok, ?_⟩
    simpa [scan, List.reverse_cons, List.append_assoc] using h2.2

end Dyadic
