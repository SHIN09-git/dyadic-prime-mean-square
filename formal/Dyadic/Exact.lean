import Std

namespace Dyadic

/-- Integer scales for ordinate endpoints and for reciprocal-zero weights. -/
def Q : Nat := 10 ^ 10
def S : Nat := 10 ^ 17
def B : Nat := 6 * Q

structure Cell where
  lo : Nat
  w : Nat
deriving DecidableEq, Repr

/-- The enclosure for an ordinate is [lo/Q, (lo+3)/Q]. -/
def weightOK (z : Cell) : Bool :=
  decide (4 * S ^ 2 * Q ^ 2 ≤ z.w ^ 2 * (4 * z.lo ^ 2 + Q ^ 2))

def near (p z : Cell) : Bool := decide (z.lo < B + p.lo + 3)

def units (p z : Cell) : Nat := p.w * (B + p.lo + 3 - z.lo)

structure State where
  active : List Cell
  last : Nat
  mass : Nat
  count : Nat
  pairs : Nat
  valid : Bool
deriving DecidableEq, Repr

def initial : State := ⟨[], 0, 0, 0, 0, true⟩

def step (s : State) (z : Cell) : State :=
  let keep := s.active.filter (fun p => near p z)
  let off := (keep.map (fun p => units p z)).sum
  ⟨z :: keep, z.lo, s.mass + 2 * B * z.w ^ 2 + 4 * z.w * off,
   s.count + 1, s.pairs + keep.length,
   s.valid && decide (s.last + 3 < z.lo) && weightOK z⟩

def scan (s : State) (rows : List Cell) : State := rows.foldl step s

theorem scan_append (s : State) (left right : List Cell) :
    scan s (left ++ right) = scan (scan s left) right := List.foldl_append

/-- The transparent specification deliberately includes all earlier rows. -/
def fullMass : List Cell → Nat
  | [] => 0
  | z :: past => fullMass past + 2 * B * z.w ^ 2 +
      4 * z.w * (past.map (fun p => units p z)).sum

end Dyadic
