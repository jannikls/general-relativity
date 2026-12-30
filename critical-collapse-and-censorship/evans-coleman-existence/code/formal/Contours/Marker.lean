module
public import Contours.Regions

/-! A rational test point at Re s = 0 for each residual parent. The
test is membership in the unresolved geometric region only. -/
@[expose] public section
namespace Contours
open ModeBounds Reduction

def validMarker (p : ℕ × Band) (n : ℕ) : Bool :=
  let l := p.1
  decide (0 < n ∧ l < degreeCap ∧ 10*ceiling l < n ∧ 10*p.2.lo < n ∧ n < 10*p.2.hi ∧
    10*innerCap 0 l < n ∧ n < 10*outerCap 0 ∧
    (2 ≤ l → ((cutoff l).2*n)^2 < (10000*(cutoff l).1)^2*l*(l+1))) &&
  (stored 0 l).any (fun b ↦ decide (10*b.1 < n ∧ n < 10*b.2)) &&
  (newTiles l).all (fun b ↦ decide (n < 10*b.lo ∨ 10*b.hi < n))

def TestPoint (p : ℕ × Band) (n : ℕ) : Prop :=
  0 < (n:ℝ)/10000 ∧ p.1 < degreeCap ∧
  ∀ s : ℂ, s.re = 0 → |s.im| = (n:ℝ)/10000 →
    (p.2.lo:ℝ) < 1000*|s.im| ∧ 1000*|s.im| < p.2.hi ∧
    (ceiling p.1:ℝ) < 1000*|s.im| ∧ OutsideTiles p.1 |s.im| ∧ Region stored p.1 s

theorem marker_angular {l n : ℕ} (h : 2 ≤ l → ((cutoff l).2*n)^2 <
    (10000*(cutoff l).1)^2*l*(l+1)) :
    Below l ((n:ℝ)/10000) := by
  intro hl
  have he : (((cutoff l).2:ℝ)*n)^2 < (10000*((cutoff l).1:ℝ))^2*l*(l+1) := by
    exact_mod_cast h hl
  apply lt_of_pow_lt_pow_left₀ 2 (by unfold L; positivity)
  unfold L
  rw [mul_pow ((cutoff l).1:ℝ), Real.sq_sqrt (by positivity)]
  linear_combination he / 10000^2

theorem validMarker.sound {p : ℕ × Band} {n : ℕ} (h : validMarker p n = true) :
    TestPoint p n := by
  simp only [validMarker,Bool.and_eq_true,decide_eq_true_eq] at h
  obtain ⟨⟨⟨hn,hd,hc,hl,hr,hm,hM,ha⟩,hg⟩,ht⟩ := h
  obtain ⟨g,hg,hb⟩ := List.any_eq_true.mp hg
  have hh := of_decide_eq_true hb
  refine ⟨by positivity, hd, fun s hs hi ↦ ?_⟩
  have he : ‖s‖ = |s.im| := by
    apply (sq_eq_sq₀ (norm_nonneg _) (abs_nonneg _)).mp
    rw [Complex.sq_norm, Complex.normSq_apply, hs, sq_abs]
    ring
  have lower {j : ℕ} (h : 10*j < n) : (j:ℝ) < 1000*|s.im| := by
    have hu : 10*(j:ℝ) < n := by exact_mod_cast h
    linarith
  have upper {j : ℕ} (h : n < 10*j) : 1000*|s.im| < j := by
    have hu : (n:ℝ) < 10*j := by exact_mod_cast h
    linarith
  refine ⟨lower hl,upper hr,lower hc,?_,0,by decide,?_,hi.symm ▸ marker_angular ha,
    by rw [he]; exact lower hm, by rw [he]; exact upper hM,
    g,hg,lower hh.1,upper hh.2⟩
  · intro b hb'
    exact (of_decide_eq_true (List.all_eq_true.mp ht b hb')).imp upper lower
  · refine ⟨?_,fun h ↦ False.elim (h rfl),?_⟩
    · norm_num [HalfPlane,hs]
    rw [hs,show rightEdge 0 = 2000 by decide]
    norm_num

theorem ordered_markers {ns : List ℕ}
    (hlen : openRows.length = ns.length)
    (ht : (openRows.zip ns).all (fun v ↦ validMarker v.1 v.2) = true)
    {p : ℕ × Band} (h : p ∈ openRows) : ∃ n, (p,n) ∈ openRows.zip ns ∧ TestPoint p n := by
  have he : p ∈ (openRows.zip ns).map Prod.fst := by rw [List.map_fst_zip hlen.le]; exact h
  obtain ⟨⟨q,n⟩,hp,rfl⟩ := List.mem_map.mp he
  exact ⟨n,hp,validMarker.sound (List.all_eq_true.mp ht _ hp)⟩


theorem regional_spectrum {P A : ℕ → ℂ → Prop} {r : ℂ}
    (existsMode : P 0 r) (realMode : r.im = 0) (D : Prior P r) (axial : AxialReduction A)
    (R : Angular P) (T : FiniteTests P) (Z : ZoneInputs P)
    (rest : ∀ l, l < 194 → ∀ s : ℂ, 0 < s.im → Region stored l s → Counted s (P l s)) :
    ∀ l s, HalfPlane s → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s := by
  intro l s hs
  refine ⟨⟨?_, ?_⟩, axial_exclusion axial l s hs⟩
  · intro hp
    by_contra hn
    obtain ⟨_,_,_,_,_,he,_⟩ := remainder_region existsMode realMode D axial R T hs hp hn
    obtain ⟨z,hz,hp',_,him,_⟩ := D.upper_rep hs hp
    have hu : 0 < z.im := by
      rw [him]
      linarith [Nat.cast_nonneg (α := ℝ) (ceiling l)]
    have hn' : ¬ (l = 0 ∧ z = r) := fun h ↦ hu.ne' (by rw [h.2,realMode])
    obtain ⟨hl,hr⟩ := regions_complete existsMode realMode D axial R T Z hz hp' hn'
    exact (rest l hl z hu hr).excludes hp'
  rintro ⟨rfl,rfl⟩
  exact existsMode

theorem TestPoint.both {p : ℕ × Band} {n : ℕ} (h : TestPoint p n) :
    ∃ t > 0, Region stored p.1 ⟨0,t⟩ ∧ Region stored p.1 ⟨0,-t⟩ := by
  let t := (n:ℝ)/10000
  refine ⟨t,h.1,?_,?_⟩
  · exact (h.2.2 ⟨0,t⟩ rfl (abs_of_pos h.1)).2.2.2.2
  exact (h.2.2 ⟨0,-t⟩ rfl ((abs_neg _).trans (abs_of_pos h.1))).2.2.2.2

end Contours
