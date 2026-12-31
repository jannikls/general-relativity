import B

namespace Audit
open KNCone
noncomputable section

def slope (y : ℝ) := Real.sqrt (y/(1+y))
def angular (c : ℝ) := (3*c^2-1)/2
def Root (t y : ℝ) := 0 < y ∧ Phi t y = 0
def WeylRoot (y : ℝ) := 0 < y ∧ Nu y = 0

theorem slope_sq {y : ℝ} (h : 0 ≤ y) : (slope y)^2 = y/(1+y) :=
  Real.sq_sqrt (by positivity)
theorem slope_pos {y : ℝ} (h : 0 < y) : 0 < slope y := by unfold slope; positivity
theorem slope_lt_one {y : ℝ} (h : 0 < y) : slope y < 1 := by
  have a : y/(1+y) < 1 := (div_lt_one (by positivity)).mpr (by linarith)
  nlinarith [slope_sq h.le]
theorem slope_strict {x y : ℝ} (hx : 0 < x) (h : x < y) : slope x < slope y := by
  have hy := hx.trans h
  apply Real.sqrt_lt_sqrt (by positivity)
  apply (div_lt_div_iff₀ (by positivity) (by positivity)).mpr
  nlinarith
theorem slope_triangle {a d q y : ℝ} (hy : 0 ≤ y) (hd : d^2 = 1-q^2-a^2)
    (ha : a^2 = y*d^2) : a^2 = slope y ^2*(1-q^2) := by
  rw [slope_sq hy]; exact triangle_ratio a d q y hy hd ha
theorem diagonal : slope 1 = 1 / Real.sqrt 2 := by
  unfold slope
  rw [Real.sqrt_div (by norm_num), Real.sqrt_one]; norm_num
theorem latitude_range {c : ℝ} (hc : c^2 ≤ 1) : -1/2 ≤ angular c ∧ angular c ≤ 1 := by
  unfold angular; constructor <;> nlinarith [sq_nonneg c]
theorem both_hemispheres (c : ℝ) : angular (-c) = angular c := by unfold angular; ring
theorem latitude_strict {c d : ℝ} (h : c^2 < d^2) : angular c < angular d := by
  unfold angular; linarith
theorem local_unique {c : ℝ} (hc : c^2 ≤ 1) : ∃! y, Root (angular c) y :=
  unique_root_every_latitude (latitude_range hc).1 (latitude_range hc).2
theorem local_slope_strict {c d x y : ℝ} (h : c^2 < d^2) (hd : d^2 ≤ 1)
    (u : Root (angular c) x) (v : Root (angular d) y) : slope y < slope x :=
  slope_strict v.1 (latitude_monotone (latitude_range (h.le.trans hd)).1 (latitude_strict h)
    (latitude_range hd).2 u.1 v.1 u.2 v.2)
theorem right_sign {t r y : ℝ} (a : -1/2 ≤ t) (b : t ≤ 1)
    (u : Root t r) (h : r < y) : 0 < Phi t y :=
  Phi_mono a b u.1 h u.2.ge
theorem left_sign {t r y : ℝ} (a : -1/2 ≤ t) (b : t ≤ 1)
    (u : Root t r) (p : 0 < y) (h : y < r) : Phi t y < 0 := by
  by_contra! h'
  exact (ne_of_gt (Phi_mono a b p h h')) u.2
theorem root_upper {t r y : ℝ} (a : -1/2 ≤ t) (b : t ≤ 1)
    (u : Root t r) (p : 0 < y) (h : 0 < Phi t y) : r < y := by
  rcases lt_trichotomy r y with k|k|k
  · exact k
  · rw [← k,u.2] at h; exact (lt_irrefl _ h).elim
  · exact (not_lt.mpr h.le (left_sign a b u p k)).elim
theorem root_lower {t r y : ℝ} (a : -1/2 ≤ t) (b : t ≤ 1)
    (u : Root t r) (h : Phi t y < 0) : y < r := by
  rcases lt_trichotomy y r with k|k|k
  · exact k
  · rw [k,u.2] at h; exact (lt_irrefl _ h).elim
  · exact (not_lt.mpr h.le (right_sign a b u k)).elim
theorem pole_avg {p b : ℝ} (u : Root 1 p) (v : Root 0 b) : p < b :=
  latitude_monotone (by norm_num : (-1/2:ℝ) ≤ 0) (by norm_num : (0:ℝ) < 1) le_rfl v.1 u.1 v.2 u.2
theorem avg_equator {b e : ℝ} (v : Root 0 b) (w : Root (-1/2) e) : b < e :=
  latitude_monotone le_rfl (by norm_num : (-1/2:ℝ) < 0) (by norm_num) w.1 v.1 w.2 v.2
theorem weyl_above_three {n : ℝ} (h : WeylRoot n) : 3 < n := by
  have g : Nu 3 < 0 := by unfold Nu; norm_num
  rcases lt_trichotomy 3 n with k|k|k
  · exact k
  · rw [k,h.2] at g; exact (lt_irrefl _ g).elim
  · exact (not_lt.mpr g.le (Nu_mono h.1 k h.2.ge)).elim
theorem equator_below_weyl {e n : ℝ} (w : Root (-1/2) e) (h : WeylRoot n) : e < n := by
  have u := root_upper le_rfl (by norm_num) w (by norm_num) equator_not_45.2
  linarith [weyl_above_three h]
theorem all_slopes {p b e n : ℝ} (u : Root 1 p) (v : Root 0 b)
    (w : Root (-1/2) e) (h : WeylRoot n) :
    slope p < slope b ∧ slope b < slope e ∧ slope e < slope n :=
  ⟨slope_strict u.1 (pole_avg u v), slope_strict v.1 (avg_equator v w),
   slope_strict w.1 (equator_below_weyl w h)⟩
theorem slopes_exist : ∃ p b e n, Root 1 p ∧ Root 0 b ∧ Root (-1/2) e ∧ WeylRoot n ∧
    slope p < slope b ∧ slope b < slope e ∧ slope e < slope n := by
  obtain ⟨p,hp⟩ := (unique_root_every_latitude (by norm_num : (-1/2:ℝ) ≤ 1) le_rfl).exists
  obtain ⟨b,hb⟩ := (unique_root_every_latitude (by norm_num : (-1/2:ℝ) ≤ 0) (by norm_num)).exists
  obtain ⟨e,he⟩ := (unique_root_every_latitude le_rfl (by norm_num)).exists
  obtain ⟨n,hn⟩ := neutrino_unique.exists
  exact ⟨p,b,e,n,hp,hb,he,hn,all_slopes hp hb he hn⟩
theorem equatorial_gap : Phi (-1/2) 1 = -23/62370 := by unfold Phi F0 F2; norm_num
theorem equator_above_diagonal {e : ℝ} (w : Root (-1/2) e) : 1 / Real.sqrt 2 < slope e := by
  rw [← diagonal]; exact slope_strict one_pos (root_lower le_rfl (by norm_num) w equator_not_45.1)
theorem equator_distinct {e : ℝ} (w : Root (-1/2) e) : slope e ≠ 1 / Real.sqrt 2 :=
  ne_of_gt (equator_above_diagonal w)
theorem avg_below_diagonal {b : ℝ} (v : Root 0 b) : slope b < 1 / Real.sqrt 2 := by
  rw [← diagonal]
  exact slope_strict v.1 (root_upper (by norm_num) (by norm_num) v one_pos (by unfold Phi F0 F2; norm_num))
theorem split_band {p e y : ℝ} (u : Root 1 p) (w : Root (-1/2) e)
    (a : p < y) (b : y < e) : 0 < Phi 1 y ∧ Phi (-1/2) y < 0 :=
  ⟨right_sign (by norm_num) le_rfl u a,left_sign le_rfl (by norm_num) w (u.1.trans a) b⟩
theorem band_anisotropy {p y : ℝ} (u : Root 1 p) (h : p < y) : 0 < F2 y :=
  F2_pos ((root_gt (by norm_num) le_rfl u.1 u.2).trans h).le

def boundary (y : ℝ) := (F2 y-2*F0 y)/(3*F2 y)
theorem transition_factor {y : ℝ} (c : ℝ) (h : 0 < F2 y) :
    Phi (angular c) y = 3*F2 y/2*(c^2-boundary y) := by
  unfold Phi angular boundary; field_simp; ring
theorem transition_inside {p e y : ℝ} (u : Root 1 p) (w : Root (-1/2) e)
    (a : p < y) (b : y < e) : 0 < boundary y ∧ boundary y < 1 := by
  have f := band_anisotropy u a
  obtain ⟨hp,he⟩ := split_band u w a b
  unfold Phi at hp he
  unfold boundary
  exact ⟨div_pos (by linarith) (by positivity), (div_lt_one (by positivity)).mpr (by linarith)⟩
theorem focusing_caps {c y : ℝ} (h : 0 < F2 y) :
    0 < Phi (angular c) y ↔ boundary y < c^2 := by
  rw [transition_factor c h,mul_pos_iff_of_pos_left (by positivity),sub_pos]
theorem defocusing_belt {c y : ℝ} (h : 0 < F2 y) :
    Phi (angular c) y < 0 ↔ c^2 < boundary y := by
  rw [transition_factor c h, ← neg_pos, ← mul_neg, mul_pos_iff_of_pos_left (by positivity), neg_pos, sub_neg]
theorem null_latitude {c y : ℝ} (h : 0 < F2 y) :
    Phi (angular c) y = 0 ↔ c^2 = boundary y := by
  rw [transition_factor c h,mul_eq_zero,or_iff_right (by positivity : 3*F2 y/2 ≠ 0),sub_eq_zero]
theorem magic_latitude {c : ℝ} (h : c^2 = 1/3) (y : ℝ) : Phi (angular c) y = F0 y := by
  unfold Phi angular; rw [h]; ring
theorem weyl_flavours {N : ℕ} (h : 1 ≤ N) (y : ℝ) : (N:ℝ)*Nu y = 0 ↔ Nu y = 0 := by
  have p : 0 < (N:ℝ) := by exact_mod_cast h
  rw [mul_eq_zero,or_iff_right p.ne']
theorem weyl_below {n y : ℝ} (u : WeylRoot n) (p : 0 < y) (h : y < n) : Nu y < 0 := by
  by_contra! h'
  exact (ne_of_gt (Nu_mono p h h')) u.2
theorem weyl_above {n y : ℝ} (u : WeylRoot n) (h : n < y) : 0 < Nu y :=
  Nu_mono u.1 h u.2.ge
theorem leading_negative {N : ℕ} (h : 1 ≤ N) {y : ℝ} (t : ℝ) (g : Nu y < 0) :
    ∃ b > 0, ∀ d, 0 < d → d < b → (N:ℝ)*Nu y*d^6 + Phi t y*d^10 < 0 := by
  have p : 0 < (N:ℝ) := by exact_mod_cast h
  obtain ⟨b,hb,f⟩ := neutrino_dominates ((N:ℝ)*Nu y/3) (Phi t y)
    (div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg p g) (by norm_num))
  exact ⟨b,hb,fun d hd k => by linarith [f d hd k]⟩
theorem leading_positive {N : ℕ} (h : 1 ≤ N) {y : ℝ} (t : ℝ) (g : 0 < Nu y) :
    ∃ b > 0, ∀ d, 0 < d → d < b → 0 < (N:ℝ)*Nu y*d^6 + Phi t y*d^10 := by
  have p : 0 < (N:ℝ) := by exact_mod_cast h
  obtain ⟨b,hb,f⟩ := neutrino_dominates (-((N:ℝ)*Nu y/3)) (-Phi t y) (by simp only [neg_lt_zero]; positivity)
  exact ⟨b,hb,fun d hd k => by linarith [f d hd k]⟩

end
end Audit
#print axioms Audit.slope_sq
#print axioms Audit.slope_pos
#print axioms Audit.slope_lt_one
#print axioms Audit.slope_strict
#print axioms Audit.slope_triangle
#print axioms Audit.diagonal
#print axioms Audit.latitude_range
#print axioms Audit.both_hemispheres
#print axioms Audit.latitude_strict
#print axioms Audit.local_unique
#print axioms Audit.local_slope_strict
#print axioms Audit.right_sign
#print axioms Audit.left_sign
#print axioms Audit.root_upper
#print axioms Audit.root_lower
#print axioms Audit.pole_avg
#print axioms Audit.avg_equator
#print axioms Audit.weyl_above_three
#print axioms Audit.equator_below_weyl
#print axioms Audit.all_slopes
#print axioms Audit.slopes_exist
#print axioms Audit.equatorial_gap
#print axioms Audit.equator_above_diagonal
#print axioms Audit.equator_distinct
#print axioms Audit.avg_below_diagonal
#print axioms Audit.split_band
#print axioms Audit.band_anisotropy
#print axioms Audit.transition_factor
#print axioms Audit.transition_inside
#print axioms Audit.focusing_caps
#print axioms Audit.defocusing_belt
#print axioms Audit.null_latitude
#print axioms Audit.magic_latitude
#print axioms Audit.weyl_flavours
#print axioms Audit.weyl_below
#print axioms Audit.weyl_above
#print axioms Audit.leading_negative
#print axioms Audit.leading_positive
