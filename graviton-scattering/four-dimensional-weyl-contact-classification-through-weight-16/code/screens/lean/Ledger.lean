import Core16

namespace W16

/-- Torus multiplicities at (p,q), (p+2,q), (p,q+2), (p+2,q+2). -/
structure Box where
  center : ℤ
  east : ℤ
  north : ℤ
  diagonal : ℤ
  deriving DecidableEq

def highest (b : Box) := b.center - b.east - b.north + b.diagonal

/-- Consecutive exterior powers of the translation vector. Grade two splits. -/
structure Projection where
  scalar0 : Box
  vectorOne : Box
  left2 : Box
  right2 : Box
  vector3 : Box
  scalar4 : Box
  deriving DecidableEq

def count (p : Projection) : ℤ :=
  highest p.scalar0 - highest p.vectorOne + highest p.left2 + highest p.right2 -
    highest p.vector3 + highest p.scalar4

structure Sector where
  w : ℕ
  m : ℕ
  b : ℕ
  derivatives : ℕ
  raw : Projection
  n : ℕ
  fourth : Grid
  augmented : Grid

inductive Test where
  | fourth
  | augmented

def columns (s : Sector) : Test → Grid
  | .fourth => s.fourth
  | .augmented => s.augmented

def Certified (n : ℕ) (g : Grid) := ∃ u d, valid n u g d = true

structure Sound (s : Sector) : Prop where
  budget : 2*s.m + s.derivatives = s.w
  helicity : s.b ≤ s.m
  projection : count s.raw = (s.n : ℤ)
  fourth : Certified s.n s.fourth
  augmented : Certified s.n s.augmented

theorem certified_empty : Certified 0 [] := ⟨[],1,by decide +kernel⟩

theorem Sound.certificate {s : Sector} (hs : Sound s) (t : Test) :
    Certified s.n (columns s t) := by
  cases t
  · exact hs.fourth
  · exact hs.augmented

variable (F : Type) [Field F] [CharZero F]

theorem Sound.visible {s : Sector} (hs : Sound s) (t : Test) :
    (screen F s.n (columns s t)).rank = s.n := by
  obtain ⟨u,d,h⟩ := hs.certificate t
  exact checked_rank F h

theorem Sound.projected_rank {s : Sector} (hs : Sound s) (t : Test) :
    ((screen F s.n (columns s t)).rank : ℤ) = count s.raw := by
  rw [hs.visible F t, hs.projection]

theorem Sound.rigid {s : Sector} (hs : Sound s) (t : Test) (x : Fin s.n → F)
    (hx : (screen F s.n (columns s t)).mulVec x = 0) : x = 0 := by
  obtain ⟨u,d,h⟩ := hs.certificate t
  exact checked_kernel F h x hx

def AllSound (l : List Sector) := ∀ s ∈ l, Sound s

theorem empty_sound : AllSound [] := by simp [AllSound]

theorem extend_sound {s : Sector} {l : List Sector}
    (hs : Sound s) (hl : AllSound l) : AllSound (s :: l) := by
  intro q hq
  rcases List.mem_cons.mp hq with rfl | h
  · exact hs
  · exact hl q h

def size (l : List Sector) := (l.map Sector.n).sum

noncomputable def rankSum (t : Test) (l : List Sector) :=
  (l.map fun s => (screen F s.n (columns s t)).rank).sum

theorem sum_rank {l : List Sector} (h : AllSound l) (t : Test) :
    rankSum F t l = size l := by
  unfold rankSum size
  exact congrArg List.sum (List.map_congr_left (fun s hs => (h s hs).visible F t))

theorem select_sound {l : List Sector} (h : AllSound l) (p : Sector → Bool) :
    AllSound (l.filter p) := fun s hs => h s (List.mem_filter.mp hs).1

abbrev Coefficients (F : Type) (l : List Sector) := (s : {s // s ∈ l}) → Fin s.val.n → F

def evalAll (l : List Sector) (t : Test) (x : Coefficients F l) : Coefficients F l :=
  fun s => (screen F s.val.n (columns s.val t)).mulVec (x s)

theorem direct_kernel {l : List Sector} (h : AllSound l) (t : Test) (x : Coefficients F l)
    (hx : evalAll F l t x = 0) : x = 0 := by
  funext s
  exact (h s.val s.property).rigid F t (x s) (congrFun hx s)

theorem direct_injective {l : List Sector} (h : AllSound l) (t : Test) :
    Function.Injective (evalAll F l t) := by
  intro x y he
  funext s
  obtain ⟨u,d,hv⟩ := (h s.val s.property).certificate t
  exact checked_injective F hv (congrFun he s)

end W16
