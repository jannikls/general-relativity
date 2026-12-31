import Rigidity
import Mathlib.Tactic.Ring

namespace W16
abbrev Word16 := List ℕ
abbrev Graph16 := Word16 × Word16
abbrev Spin16 := ℤ × ℤ
abbrev Soft16 := Spin16 × Spin16

-- The two vertices of an edge are its two base-eight digits.
def oriented (m e : ℕ) := e/8 != e%8 && e/8 < m && e%8 < m
def hits (w : Word16) (i : ℕ) :=
  w.countP fun e => e/8 == i || e%8 == i

def correctGraph (s : Sector) (g : Graph16) :=
  let slots := List.range s.m
  let L := hits g.1
  let T := hits g.2
  (g.1 ++ g.2).all (oriented s.m) &&
  g.1.length + g.2.length == s.w &&
  (slots.map fun i => min (L i) (T i)).sum == s.derivatives &&
  slots.all fun i => if i < s.m - s.b then L i == T i + 4 else T i == L i + 4

structure Ray16 where
  dual : Bool
  signs : List ℕ
  soft : List Soft16
  c : ℕ
  raw : ℕ
  degree : ℕ

def wedge16 (u v : Spin16) := u.1*v.2 - u.2*v.1

def transfer (l : List Soft16) : ℤ :=
  (l.map fun p => p.1.1*p.2.1).sum * (l.map fun p => p.1.2*p.2.2).sum -
  (l.map fun p => p.1.1*p.2.2).sum * (l.map fun p => p.1.2*p.2.1).sum

def rayOK (s : Sector) (r : Ray16) :=
  let h := r.signs
  let x := h.getD (if r.dual then 1 else 0) 0
  let y := h.getD (if r.dual then 0 else 1) 0
  let z := r.soft.getD 0 ((0,0),(0,0))
  h.length == s.m && h.all (fun a => a ≤ 1) && h.sum + s.b == s.m &&
  r.soft.length + 2 == s.m && r.c ≤ r.soft.length &&
  r.soft.all (fun p => p.1 != (0,0) && p.2 != (0,0)) &&
  transfer r.soft != 0 &&
  (r.soft.take r.c).all (fun p => wedge16 p.1 z.1 == 0 && wedge16 p.2 z.2 == 0) &&
  r.raw ≤ s.w && r.degree + 4*y == r.raw + 4*x && 4 ≤ r.degree

def genericOK (s : Sector) (r : Ray16) :=
  rayOK s r && r.c == 0 && r.degree == 4

def restrictedOK (s : Sector) (r : Ray16) :=
  rayOK s r && 0 < r.c && s.m ≤ r.c + r.degree

def extraOK (s : Sector) (r : Ray16) :=
  rayOK s r && s.m == r.c + 5 && r.degree == 4

structure Geometry where
  sector : Sector
  graphs : List Graph16
  general : List Ray16
  plane : List Ray16
  added : List Ray16

def sizedGrid (n : ℕ) (g : Grid) := g.length == n && g.all fun r => r.length == n

def admissible (g : Geometry) :=
  let s := g.sector
  g.graphs.length == s.n && g.general.length == s.n &&
  g.plane.length == retained s && g.added.length == missed s &&
  g.plane.length + g.added.length == s.n &&
  sizedGrid s.n s.fourth && sizedGrid s.n s.augmented &&
  g.graphs.all (correctGraph s) && g.general.all (genericOK s) &&
  g.plane.all (restrictedOK s) && g.added.all (extraOK s)

theorem momentum16 (u v K : ℤ) :
    (1 : ℤ) * (u+K*v) + (-K)*v = u ∧ (0 : ℤ)*(u+K*v) + 1*v = v := by
  simp

theorem hard_brackets16 (u v : Spin16) (K : ℤ) :
    wedge16 (1,0) (-K,1) = 1 ∧
    wedge16 (u.1+K*v.1,u.2+K*v.2) v = wedge16 u v := by
  constructor <;> simp only [wedge16] <;> ring

theorem raw_fourth16 (x y e : ℕ) (hx : x ≤ 1) (hy : y ≤ 1)
    (h : 4+4*y = e+4*x) : e = 0 ∨ e = 4 ∨ e = 8 := by omega

theorem added_fails_old16 (s : Sector) (r : Ray16) (he : extraOK s r = true) :
    restrictedOK s r = false := by
  simp [extraOK] at he
  simp [restrictedOK, he.1.2, he.2]

end W16
