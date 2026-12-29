import Joint.Angular
namespace QG.Wit
structure Site where
  B : Bool
  J : ℕ
  p : ℕ

def good (s : Site) := if s.B then 4 ≤ s.J else s.J % 2 = 0

def evalI (l : List Site) (f : Bool → ℕ → ℤ) := (l.map fun s => (s.p : ℤ) * f s.B s.J).sum
def ones (_ : Bool) (_ : ℕ) : ℤ := 1
def bal (B : Bool) (_ : ℕ) : ℤ := if B then 1 else -1
def exch (B : Bool) (J : ℕ) : ℤ := (if B then 21 else 0) - (J:ℤ)*(J+1)
def line (i j : ℕ) (B : Bool) (J : ℕ) := nInt B J i j

def valid (l : List Site) : Bool :=
  l.all (fun s => if s.B then decide (4 ≤ s.J) else decide (s.J % 2 = 0)) &&
  decide (0 < evalI l ones) && decide (0 < evalI l exch) && decide (evalI l bal = 0)

def testRow (l : List Site) (n : ℕ) : Bool :=
  (List.range ((n+1)/2)).all fun i => decide (evalI l (line i (n-i)) = 0)

structure Fits (l : List Site) (N : ℕ) : Prop where
  ok : ∀ s ∈ l, good s
  mass : 0 < evalI l ones
  plus : 0 < evalI l exch
  both : evalI l bal = 0
  rows : ∀ i j, i < j → 2 ≤ i+j → i+j ≤ N → evalI l (line i j) = 0

theorem fits_of_test {l : List Site} {N : ℕ} (a : valid l = true)
    (b : ∀ k, 2 ≤ k → k ≤ N → testRow l k = true) : Fits l N := by
  simp only [valid,Bool.and_eq_true,List.all_eq_true,decide_eq_true_eq] at a
  refine ⟨?_, a.1.1.2, a.1.2, a.2, ?_⟩
  · intro s hs
    have := a.1.1.1 s hs
    unfold good
    split <;> simp_all only [Bool.false_eq_true,↓reduceIte,decide_eq_true_eq]
  · intro i j h hl hu
    have := b (i+j) hl hu
    simp only [testRow,List.all_eq_true,List.mem_range,decide_eq_true_eq] at this
    simpa using this i (by omega)
end QG.Wit
