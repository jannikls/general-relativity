module
public import Coverage.Coverage

/-! Eight half-open real-part intervals. Modulus and height bounds in
this module are integer thousandths. -/
@[expose] public section
namespace Coverage

open ModeBounds Reduction
open Contours (Outside)

def leftEdge (k : ℕ) : ℕ :=
  [0,2000,4000,6000,7000,8000,8300,8450][k]?.getD 0

def rightEdge (k : ℕ) : ℕ :=
  [2000,4000,6000,7000,8000,8300,8450,8900][k]?.getD 0

def zoneStop (k : ℕ) : ℕ :=
  [194,150,108,72,72,38,38,16][k]?.getD 0

def zoneHeight (k : ℕ) : ℕ :=
  1000*[945,765,605,445,445,260,100,100][k]?.getD 0

def outerCap (k : ℕ) : ℕ := min (zoneHeight k) (1000*modulusCap)

def innerCap (k l : ℕ) : ℕ := 1000*(
  if k = 0 then (
    if l < 108 then 0 else if l < 112 then 35 else if l < 118 then 47 else
    if l < 124 then 65 else if l < 132 then 86 else if l < 140 then 114 else
    if l < 150 then 145 else if l < 162 then 190 else if l < 170 then 250 else
    if l < 180 then 310 else 400)
  else if k = 1 then (
    if l < 88 then 0 else if l < 96 then 44 else if l < 104 then 70 else
    if l < 115 then 100 else if l < 132 then 135 else 210)
  else if k = 2 then (if l < 72 then 0 else if l < 84 then 60 else 110)
  else if k = 3 then (if l < 53 then 0 else 60)
  else if k = 4 then (if l < 44 then 0 else if l < 53 then 55 else 60)
  else if k ≤ 6 ∧ 32 ≤ l then 44 else 0)

def InZone (k : ℕ) (s : ℂ) : Prop :=
  HalfPlane s ∧ (k ≠ 0 → (leftEdge k:ℝ) ≤ 1000*s.re) ∧ 1000*s.re < rightEdge k

theorem zone_edges :
    ∀ i : Fin 8, 1 ≤ rightEdge i.val ∧ leftEdge 0 = 0 ∧
      (i.val < 7 → rightEdge i.val = leftEdge (i.val+1)) ∧ rightEdge 7 = 8900 := by
  decide

theorem zone_cover {s : ℂ} (hs : HalfPlane s) (hr : s.re < 8.9) :
    ∃ k < 8, InZone k s := by
  suffices ∀ j < 8, 1000*s.re < rightEdge j → ∃ k < 8, InZone k s by
    apply this 7 (by decide)
    rw [(zone_edges 0).2.2.2]
    norm_num
    linarith
  intro j hj
  induction j with
  | zero => exact fun hh ↦ ⟨0,hj,hs,by simp,hh⟩
  | succ j ih =>
    intro hh
    rcases lt_or_ge (1000*s.re) (rightEdge j) with h|h
    · exact ih (by omega) h
    rw [(zone_edges ⟨j,by omega⟩).2.2.1 (by simpa using Nat.lt_of_succ_lt_succ hj)] at h
    exact ⟨j+1,hj,hs,fun _ ↦ h,hh⟩

theorem zone_norm {s : ℂ} {k : ℕ} (hk : k < 8) (hz : InZone k s) :
    (leftEdge k:ℝ)^2 + (1000*|s.im|)^2 ≤ (1000*‖s‖)^2 ∧
    (1000*‖s‖)^2 ≤ (rightEdge k:ℝ)^2 + (1000*|s.im|)^2 := by
  have he : (1000*‖s‖)^2 = (1000*s.re)^2 + (1000*|s.im|)^2 := by
    rw [mul_pow, Complex.sq_norm, Complex.normSq_apply, mul_pow, mul_pow, sq_abs]
    ring
  rw [he]
  refine ⟨add_le_add_left ?_ _, add_le_add_left ?_ _⟩
  · by_cases h : k = 0
    · rw [h, (zone_edges 0).2.1, Nat.cast_zero, zero_pow (by decide)]
      exact sq_nonneg _
    exact pow_le_pow_left₀ (by positivity) (hz.2.1 h) _
  have hr : (1:ℝ) ≤ rightEdge k := by exact_mod_cast (zone_edges ⟨k,hk⟩).1
  have hl := hz.1
  unfold HalfPlane at hl
  nlinarith [hz.2.2]

def ZoneInputs (P : ℕ → ℂ → Prop) : Prop :=
  ∀ k, k < 8 → ∀ l s, InZone k s →
    zoneStop k ≤ l ∨ (0 < innerCap k l ∧ 1000*‖s‖ ≤ innerCap k l) ∨
      (zoneHeight k:ℝ) ≤ 1000*‖s‖ → Nonempty (GaugeProblem s (P l s))

def singleGap (a b : ℕ) : List (ℕ × ℕ) := if a < b then [(a,b)] else []

def gaps (y : ℕ) : ℕ → List Band → List (ℕ × ℕ)
  | a, [] => singleGap a y
  | a, b :: bs => singleGap a (min b.lo y) ++ gaps y (max a b.hi) bs

def Between (t : ℝ) (g : ℕ × ℕ) : Prop := (g.1:ℝ) < t ∧ t < g.2

theorem gap_present {a b : ℕ} {t : ℝ} (ha : (a:ℝ) < t) (hb : t < b) :
    (a,b) ∈ singleGap a b := by
  have h : a < b := by exact_mod_cast ha.trans hb
  simp [singleGap, h]

theorem find_gap {a y : ℕ} {t : ℝ} {bs : List Band}
    (ho : Outside t bs) (ha : (a:ℝ) < t) (hy : t < y) :
    ∃ g ∈ gaps y a bs, Between t g := by
  induction bs generalizing a with
  | nil => exact ⟨(a,y), gap_present ha hy, ha, hy⟩
  | cons b bs ih =>
    rw [gaps]
    rcases ho b List.mem_cons_self with h|h
    · have he : t < (↑(min b.lo y):ℝ) := by rw [Nat.cast_min]; exact lt_min h hy
      exact ⟨_,List.mem_append_left _ (gap_present ha he),ha,he⟩
    obtain ⟨g,hg,hb⟩ := ih (fun v hv ↦ ho v (List.mem_cons_of_mem _ hv))
      (a := max a b.hi) (by rw [Nat.cast_max]; exact max_lt ha h)
    exact ⟨g,List.mem_append_right _ hg,hb⟩

def possible (k l : ℕ) (g : ℕ × ℕ) : Bool :=
  !hit l g.1 && decide (
    leftEdge k ^ 2 + g.1 ^ 2 < outerCap k ^ 2 ∧
    innerCap k l ^ 2 < rightEdge k ^ 2 + g.2 ^ 2 ∧
    (2 ≤ l → ((cutoff l).2 * innerCap k l) ^ 2 <
      ((cutoff l).2 * rightEdge k) ^ 2 + (1000*(cutoff l).1)^2*l*(l+1)))

def candidate (k l : ℕ) : List (ℕ × ℕ) :=
  if l < zoneStop k ∧ l < degreeCap then
    (gaps (zoneHeight k) (Charts.anchor l) (newTiles l)).filter (possible k l)
  else []

theorem ratio_possible {l k : ℕ} (hl : 2 ≤ l) (hu : l < 194)
    {s : ℂ} (ht : Below l |s.im|) (hf : (innerCap k l:ℝ) < 1000*‖s‖)
    (hn : (1000*‖s‖)^2 ≤ (rightEdge k:ℝ)^2 + (1000*|s.im|)^2) :
    ((cutoff l).2 * innerCap k l) ^ 2 <
    ((cutoff l).2 * rightEdge k) ^ 2 + (1000*(cutoff l).1)^2*l*(l+1) := by
  let p : ℝ := (cutoff l).1
  let q : ℝ := (cutoff l).2
  have hq : 0 < q := by
    have hc := (current_check ⟨l,hu⟩ hl).2.1
    unfold q
    exact_mod_cast hc
  have hh : q*(1000*|s.im|) ≤ 1000*p*L l := by
    have h : q*|s.im| < p*L l := ht hl
    linarith
  have hs : (q*(1000*|s.im|))^2 ≤ (1000*p*L l)^2 :=
    pow_le_pow_left₀ (by positivity) hh 2
  have hre : (q*(innerCap k l:ℝ))^2 < (q*rightEdge k)^2 + (1000*p*L l)^2 := by
    have hf' := pow_lt_pow_left₀ hf (by positivity) (show (2:ℕ) ≠ 0 by decide)
    linarith only [hs,mul_lt_mul_of_pos_left (hf'.trans_le hn) (sq_pos_of_pos hq)]
  unfold L at hre
  rw [mul_pow (1000*p), Real.sq_sqrt (by positivity)] at hre
  rw [← mul_assoc] at hre
  unfold p q at hre
  exact_mod_cast hre

theorem gap_ok {P : ℕ → ℂ → Prop} {r : ℂ} (R : Angular P) (D : Prior P r)
    {k l : ℕ} (hk : k < 8) (hu : l < 194)
    {s : ℂ} (hz : InZone k s) (hp : P l s) (ht : Below l |s.im|)
    (hf : (innerCap k l:ℝ) < 1000*‖s‖) (hc : 1000*‖s‖ < outerCap k)
    {g : ℕ × ℕ} (hg : Between (1000*|s.im|) g) : possible k l g = true := by
  obtain ⟨hl,hr⟩ := zone_norm hk hz
  have ha : hit l g.1 = false := Bool.eq_false_iff.mpr fun h ↦
    hg.1.not_ge (R.below D hu h hz.1 hp).le
  unfold possible
  rw [ha]
  simp only [Bool.not_false, Bool.true_and, decide_eq_true_eq]
  have lt2 {x y : ℝ} (h : x < y) (hx : 0 ≤ x) : x^2 < y^2 := by nlinarith
  refine ⟨?_,?_,fun h ↦ ratio_possible h hu ht hf hr⟩
  · have h : (leftEdge k:ℝ)^2 + (g.1:ℝ)^2 < (outerCap k:ℝ)^2 := by
      linarith only [hl,lt2 hc (by positivity),lt2 hg.1 (by positivity)]
    exact_mod_cast h
  have h : (innerCap k l:ℝ)^2 < (rightEdge k:ℝ)^2 + (g.2:ℝ)^2 := by
    linarith only [hr,lt2 hf (by positivity),lt2 hg.2 (by positivity)]
  exact_mod_cast h

def Region (gapsOf : ℕ → ℕ → List (ℕ × ℕ)) (l : ℕ) (s : ℂ) : Prop :=
  ∃ k < 8, InZone k s ∧ Below l |s.im| ∧
    (innerCap k l:ℝ) < 1000*‖s‖ ∧ 1000*‖s‖ < outerCap k ∧
    ∃ g ∈ gapsOf k l, Between (1000*|s.im|) g

theorem candidate_complete {P A : ℕ → ℂ → Prop} {r : ℂ}
    (existsMode : P 0 r) (realMode : r.im = 0) (D : Prior P r) (axial : AxialReduction A)
    (R : Angular P) (T : FiniteTests P) (Z : ZoneInputs P) {l : ℕ} {s : ℂ}
    (hs : HalfPlane s) (hp : P l s) (hne : ¬ (l = 0 ∧ s = r)) :
    l < 194 ∧ Region candidate l s := by
  obtain ⟨hl,_,hmo,hr,_,_,ht,ho,_⟩ :=
    remainder_region existsMode realMode D axial R T hs hp hne
  have hu : l < 194 := lt_of_not_ge (fun h ↦
    gauge_iff.mp (D.degree_or_radius l s hs (Or.inl h)) hp)
  have ha : (Charts.anchor l:ℝ) < 1000*|s.im| := lt_of_not_ge fun h ↦
    hne (Charts.anchored D T.old hu s hs h hp)
  obtain ⟨k,hk,hz⟩ := zone_cover hs hr
  have hw := Z k hk l s hz
  have hstop : l < zoneStop k := lt_of_not_ge (fun h ↦ gauge_iff.mp (hw (Or.inl h)) hp)
  have he : 1000*|s.im| ≤ 1000*‖s‖ :=
    mul_le_mul_of_nonneg_left (Complex.abs_im_le_norm _) (by norm_num)
  have hf : (innerCap k l:ℝ) < 1000*‖s‖ := by
    by_cases h : 0 < innerCap k l
    · exact lt_of_not_ge (fun hu' ↦ gauge_iff.mp (hw (Or.inr (Or.inl ⟨h,hu'⟩))) hp)
    rw [Nat.eq_zero_of_not_pos h, Nat.cast_zero]
    exact ((Nat.cast_nonneg _).trans_lt ha).trans_le he
  have hm : 1000*‖s‖ < zoneHeight k :=
    lt_of_not_ge (fun h ↦ gauge_iff.mp (hw (Or.inr (Or.inr h))) hp)
  have hc : 1000*‖s‖ < outerCap k := by
    rw [outerCap,Nat.cast_min,Nat.cast_mul]
    exact lt_min hm (by norm_num; linarith)
  obtain ⟨g,hg,hb⟩ := find_gap ho ha (he.trans_lt hm)
  refine ⟨hu,k,hk,hz,ht,hf,hc,g,?_,hb⟩
  rw [candidate, ite_eq_left (And.intro hstop hl)]
  exact List.mem_filter.mpr ⟨hg,gap_ok R D hk hu hz hp ht hf hc hb⟩

end Coverage
