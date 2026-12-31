import Classification

namespace W16
set_option maxHeartbeats 6000000
set_option maxRecDepth 8192

/-- The selected finite-plane rows come first in the augmented matrices. -/
def missed (s : Sector) : ℕ :=
  if s.w = 16 ∧ ((s.m = 7 ∧ (s.b = 0 ∨ s.b = 7)) ∨
    (s.m = 8 ∧ (s.b = 0 ∨ s.b = 2 ∨ s.b = 3 ∨ s.b = 5 ∨ s.b = 6 ∨ s.b = 8))) then 1 else 0

def retained (s : Sector) : ℕ := s.n - missed s

def oldRows (s : Sector) : Matrix (Fin (retained s)) (Fin s.n) ℚ :=
  (screen ℚ s.n s.augmented).submatrix (Fin.castLE (Nat.sub_le _ _)) id

theorem prefix_rank (s : Sector) (hs : Sound s) : (oldRows s).rank = retained s := by
  obtain ⟨u,d,h⟩ := hs.augmented
  let f : Fin (retained s) → Fin s.n := Fin.castLE (Nat.sub_le _ _)
  let inv := (d : ℚ)⁻¹ • left ℚ s.n u
  have inv_ok : screen ℚ s.n s.augmented * inv = 1 :=
    mul_eq_one_comm.mp (left_inverse ℚ h)
  have he : oldRows s * inv.submatrix id f = 1 := by
    change (screen ℚ s.n s.augmented).submatrix f id * inv.submatrix id f = _
    rw [← Matrix.submatrix_mul _ _ _ _ _ Function.bijective_id, inv_ok]
    ext i j
    rw [Matrix.submatrix_apply, Matrix.one_apply, Matrix.one_apply]
    have hi : Function.Injective f := Fin.castLE_injective _
    simp [hi.eq_iff]
  have hl := Matrix.rank_mul_le_left (oldRows s) (inv.submatrix id f)
  rw [he, Matrix.rank_one, Fintype.card_fin] at hl
  exact Nat.le_antisymm (by simpa using (oldRows s).rank_le_card_height) hl

theorem old_rank_sum :
    (w16.map (fun s => (oldRows s).rank)).sum = 140 := by
  have e : w16.map (fun s => (oldRows s).rank) = w16.map retained :=
    List.map_congr_left (fun s hs => prefix_rank s (all_16 s hs))
  rw [e]
  decide +kernel

theorem missing_seven :
    ((w16.filter fun s => s.m == 7).map missed).sum = 2 := by decide +kernel
theorem missing_eight :
    ((w16.filter fun s => s.m == 8).map missed).sum = 6 := by decide +kernel
theorem missing_total : (w16.map missed).sum = 8 := by decide +kernel

/-- Dot products with the four representatives of the lost directions. -/
-- Here v is by columns, so use selected entries explicitly for rows.
def pairResponse (v : Grid) (x y : ℤ) (i : ℕ) := x * entry v 0 i + y * entry v 1 i

theorem plane7_invisible : pairResponse V_A_16_7_0 (-5) 3 0 = 0 := by decide +kernel
theorem plane7_added : pairResponse V_A_16_7_0 (-5) 3 1 = -91821667392 := by decide +kernel
theorem plane8_same : pairResponse V_A_16_8_0 0 (-1) 0 = 0 ∧
    pairResponse V_A_16_8_0 0 (-1) 1 = -25798901760 := by decide +kernel
theorem plane8_pair : pairResponse V_A_16_8_2 0 (-1) 0 = 0 ∧
    pairResponse V_A_16_8_2 0 (-1) 1 = -11943936 := by decide +kernel
theorem plane8_triangle : entry V_A_16_8_3 0 0 = 164602368 := by decide +kernel

theorem single_square_escape (c d : ℕ) (hc : c ≤ 1) (hd : d ≤ 5) : d < 7-c := by omega
theorem three_blocks_escape (c d : ℕ) (hc : c ≤ 3) (hd : d ≤ 4) : d < 8-c := by omega
theorem three_weak_cutoff (m c : ℕ) (h : m = c + 5) : 4 < m-c ∧ m-c = 5 := by omega

theorem early_cost (N M : ℕ) (h : 2*N < M) (hi : M ≤ 6) : N ≤ 2 := by omega
theorem three_cost (i j k M : ℕ) (hi : M ≤ 2*i) (hj : M ≤ 2*j)
    (hk : M ≤ 2*k) (hm : 0 < M) : M < i+j+k := by omega
theorem two_cost (i j M : ℕ) (hi : M ≤ 2*i) (hj : M ≤ 2*j) (h : i+j ≤ M) :
    i = j ∧ 2*i = M := by omega

/-- Explicit first-contact hypothesis. Compare weights before multiplicities. -/
def stage (s : Sector) := 10*s.w+s.m

variable (F : Type) [Field F] [CharZero F]

def FirstRows (l : List Sector) (t : Test) (x : Coefficients F l) : Prop :=
  ∀ s : {s // s ∈ l},
  (∀ r : {r // r ∈ l}, stage r.val < stage s.val → x r = 0) →
  (screen F s.val.n (columns s.val t)).mulVec (x s) = 0

theorem stage_induction {l : List Sector} (hs : AllSound l) {t : Test}
    {x : Coefficients F l} (hx : FirstRows F l t x) : x = 0 := by
  have p (j : ℕ) : ∀ s : {s // s ∈ l}, stage s.val = j → x s = 0 := by
    induction j using Nat.strong_induction_on with
    | ind j ih =>
      intro s e
      apply (hs s.val s.property).rigid F t
      apply hx s
      intro r hr
      exact ih (stage r.val) (by omega) r rfl
  funext s
  exact p (stage s.val) s rfl

theorem first_contact_16 {x : Coefficients F w16} {t : Test}
    (h : FirstRows F w16 t x) : x = 0 :=
  stage_induction F all_16 h

theorem first_contact_through16 {x : Coefficients F through16} {t : Test}
    (h : FirstRows F through16 t x) : x = 0 :=
  stage_induction F all_through16 h

/-- At first contact only, identify samples with the balanced fourth coefficient
and impose the physical upper degree. The two premises are separate. -/
theorem conditional_two_mode {x : Coefficients F through16}
    (signal : (s : {s // s ∈ through16}) → Fin s.val.n → ℕ → F)
    (matching : ∀ s, (∀ r, stage r.val < stage s.val → x r = 0) →
      ∀ i, (screen F s.val.n s.val.fourth).mulVec (x s) i = signal s i 4)
    (growth : ∀ s, (∀ r, stage r.val < stage s.val → x r = 0) →
      ∀ i d, 3 < d → signal s i d = 0) : x = 0 := by
  apply first_contact_through16 F (t := .fourth)
  intro s prior
  funext i
  exact (matching s prior i).trans (growth s prior i 4 (by decide))

end W16
