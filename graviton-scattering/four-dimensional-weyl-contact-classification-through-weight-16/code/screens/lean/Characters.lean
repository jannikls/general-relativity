import Classification
namespace W16
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

-- Encode the two weight coordinates as counts of upper spinor components.
-- The two strides are 48 and 33*48 binary places.
def stringSum (step width : ℕ) : ℕ :=
  ((List.range (width+1)).map fun i => (1 : ℕ) <<< (step*i)).sum

def particle (bar : Bool) (r j : ℕ) :=
  stringSum (48*r) (if bar then j else j+4) *
  stringSum (1584*r) (if bar then j+4 else j)

def symmetric (bar : Bool) : ℕ → ℕ → ℕ → ℕ
  | 0,n,d => if n == 0 && d == 0 then 1 else 0
  | fuel+1,n,d =>
    if n == 0 then (if d == 0 then 1 else 0) else
    ((List.range n).map fun i =>
      ((List.range (d/(i+1)+1)).map fun j =>
        particle bar (i+1) j * symmetric bar fuel (n-(i+1)) (d-(i+1)*j)).sum).sum / n

def productChar (a b d : ℕ) :=
  ((List.range (d+1)).map fun e =>
    symmetric false a a e * symmetric true b b (d-e)).sum

def weightEntry (a b d x y : ℕ) :=
  (productChar a b d >>> (48 * ((4*a+d+x)/2 + 33*((4*b+d+y)/2)))) % 281474976710656

def getBox (a b d j x y : ℕ) : Box :=
  if j > d then ⟨0,0,0,0⟩ else
    let read := weightEntry a b (d-j)
    ⟨read x y, read (x+2) y, read x (y+2), read (x+2) (y+2)⟩

def compute (a b d : ℕ) : Projection :=
  ⟨getBox a b d 0 0 0, getBox a b d 1 1 1,
   getBox a b d 2 2 0, getBox a b d 2 0 2,
   getBox a b d 3 1 1, getBox a b d 4 0 0⟩

def expected (s : Sector) := count (compute (s.m-s.b) s.b s.derivatives)

theorem stride_bound (m d : ℕ) (hw : 2*m+d ≤ 16) : 4*m+d < 33 := by omega
theorem digit_bound (m d : ℕ) (hm : 3 ≤ m) (hw : 2*m+d ≤ 16) :
    4*m+3*d ≤ 42 := by omega
theorem base_value : (2 : ℕ)^48 = 281474976710656 := by decide +kernel

def regenerated (l : List Sector) :=
  l.all fun s => decide (compute (s.m-s.b) s.b s.derivatives = s.raw)

theorem regenerated_16 : regenerated w16 = true := by decide +kernel
theorem regenerated_14 : regenerated w14 = true := by decide +kernel
theorem regenerated_12 : regenerated w12 = true := by decide +kernel
theorem regenerated_10 : regenerated w10 = true := by decide +kernel
theorem regenerated_8 : regenerated w8 = true := by decide +kernel

theorem regenerated_through : regenerated through16 = true := by
  unfold through16 regenerated
  rw [List.all_append, List.all_append, List.all_append, List.all_append]
  exact Bool.and_eq_true_iff.mpr ⟨Bool.and_eq_true_iff.mpr ⟨Bool.and_eq_true_iff.mpr
    ⟨Bool.and_eq_true_iff.mpr ⟨regenerated_8, regenerated_10⟩, regenerated_12⟩,
    regenerated_14⟩, regenerated_16⟩

theorem exact_recount {s : Sector} (hs : s ∈ through16) : expected s = s.n := by
  have p := of_decide_eq_true (List.all_eq_true.mp regenerated_through s hs)
  unfold expected
  rw [p, (all_through16 s hs).projection]

theorem complete_rank (F : Type) [Field F] [CharZero F] {s : Sector}
    (hs : s ∈ through16) (t : Test) :
    ((screen F s.n (columns s t)).rank : ℤ) = expected s := by
  rw [exact_recount hs, (all_through16 s hs).visible F t]

end W16
