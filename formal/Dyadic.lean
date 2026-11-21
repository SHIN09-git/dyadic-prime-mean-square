import Dyadic.Fourier
import Dyadic.Counting

open Filter
namespace Dyadic

/-- The first actual bracket supplies the separation of positive and negative frequencies. -/
theorem ordinate_floor (v : ℕ → ℝ) (g : Cell → ℝ) (hb : Brackets v g)
    (hv : Monotone v) (j : ℕ) : 3 ≤ v j := by
  let z : Cell := ⟨141347251416, 7070352773248514⟩
  have hf : Certificate.rows.head? = some z := by rfl
  have hm : z ∈ Certificate.rows := List.mem_of_mem_head? (by rw [hf]; rfl)
  have he := congrArg List.head? hb.inOrder
  rw [List.head?_map, List.head?_map, hf, List.head?_range] at he
  have hzero : Cut ≠ 0 := by decide
  simp only [hzero, if_false, Option.map_some, Option.some.injEq] at he
  have hh := (hb.inside z hm).1
  change (141347251416:ℝ) ≤ (Q:ℝ) * g z at hh
  rw [he] at hh
  norm_num [Q] at hh
  exact le_trans (by linarith : (3:ℝ) ≤ v 0) (hv (Nat.zero_le j))

/-- This entry point takes a proof of the Riemann theorem as an argument.
The analytic estimates and the identification of the zero brackets are explicit inputs. -/
theorem paper_bound (v : ℕ → ℝ) (g : Cell → ℝ) (N : ℝ → ℝ)
    (rh : RiemannHypothesis) (explicitFormula : ExplicitInput v)
    (scalarFourier : ScalarFourier) (brackets : Brackets v g) (counting : CountData v N) :
    Filter.limsup meanSquare atTop < 441968/1000000 :=
  paper_bound_of_analytic_inputs v g explicitFormula
    (fourier_of_scalar scalarFourier v (ordinate_floor v g brackets counting.sorted))
    brackets (makeTailInputs v N counting) rh

end Dyadic
