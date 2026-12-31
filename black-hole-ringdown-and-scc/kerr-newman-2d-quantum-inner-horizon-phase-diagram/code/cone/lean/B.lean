import Mathlib
/-! Part B: corner polynomials from Bose/Fermi moments, unique roots, latitude ordering. y = α². -/
namespace KNCone
/-! ### Exact coefficient extraction -/
abbrev Poly2 := List (ℕ × ℕ × ℚ)   -- Σ c x^i α^j
def pmul (p q : Poly2) : Poly2 := p.flatMap fun a => q.map fun b => (a.1+b.1, a.2.1+b.2.1, a.2.2*b.2.2)
def ppow (p : Poly2) : ℕ → Poly2 | 0 => [(0,0,1)] | n+1 => pmul p (ppow p n)
def smul (k : ℚ) (p : Poly2) : Poly2 := p.map fun a => (a.1, a.2.1, k*a.2.2)
/-- `∫₀^∞ xⁿ/(e^{2πx}-1) dx`, n odd -/
def mB : ℕ → ℚ | 5 => 1/504 | 7 => 1/480 | 9 => 1/264 | 3 => 1/240 | 1 => 1/24 | _ => 0
/-- `∫₀^∞ xⁿ/(e^{2πx}+1) dx`, n odd -/
def mF : ℕ → ℚ | 1 => 1/48 | 3 => 7/1920 | 5 => 31/16128 | _ => 0
/-- contribution of one m to the coefficient of α^k; `st=1` Bose, `-1` Fermi. Even thermal powers cancel between ±m. -/
def termc (mom : ℕ → ℚ) (st m : ℚ) (k : ℕ) (P : Poly2) : ℚ :=
  (P.map fun a => (if a.1 % 2 = 1 ∧ a.2.1 = k then -a.2.2 * mom a.1 else 0)
    + (if 0 < m ∧ a.1+a.2.1+1 = k then a.2.2 * (-1)^a.1 * m^(a.1+1) / (a.1+1) * st else 0)).sum
def sg (m : ℚ) : Poly2 := [(1,0,1),(0,1,m)]
/-- weights `G_m = g0 + t P₂`, evaluated at `P₂ = t` -/
def G (t : ℚ) (m : ℚ) : Poly2 :=
  if m = 0 then smul (1-t) ([(0,0,4),(2,0,1),(0,2,4)] ++ ppow (sg 0) 2)
  else if m = 1 ∨ m = -1 then smul (1+t/2) [(0,0,4),(2,0,1)] ++ smul (1-t/2) ((0,2,3) :: ppow (sg m) 2) ++ [(1,1,-3*m*t)]
  else smul (1+t) (ppow (sg m) 2)
def Pm (t m : ℚ) : Poly2 := pmul (pmul (ppow (sg m) 3) [(2,0,1),(4,0,1)]) (G t m)
def coeffF (t : ℚ) (k : ℕ) : ℚ := (([-2,-1,0,1,2] : List ℚ).map fun m => termc mB 1 m k (Pm t m)).sum / 9
def coeffN (k : ℕ) : ℚ := (([-1/2,1/2] : List ℚ).map fun m => termc mF (-1) m k (pmul (ppow (sg m) 2) [(3,0,1),(1,0,1/4)])).sum
theorem coeff_average : (List.range 11).map (coeffF 0) = [-59/5544,0,-223/3240,0,-1457/11340,0,1/135,0,671/3780,0,52/567] := by decide +kernel
theorem coeff_pole : (List.range 11).map (coeffF 1) = [-59/5544,0,-2239/22680,0,-1271/5670,0,1/90,0,328/945,0,59/324] := by decide +kernel
theorem coeff_equator : (List.range 11).map (coeffF (-1/2)) = [-59/5544,0,-611/11340,0,-1829/22680,0,1/180,0,701/7560,0,211/4536] := by decide +kernel
theorem coeff_neutrino : (List.range 8).map coeffN = [-457/80640,0,-17/3840,0,1/768,0,1/3840,0] := by decide +kernel

/-! ### Roots.  `Φ t y`, y = α², t = P₂(cos θ) -/
noncomputable def F0 (y : ℝ) : ℝ := -59/5544 - 223/3240*y - 1457/11340*y^2 + 1/135*y^3 + 671/3780*y^4 + 52/567*y^5
noncomputable def F2 (y : ℝ) : ℝ := -113/3780*y - 31/324*y^2 + 1/270*y^3 + 641/3780*y^4 + 205/2268*y^5
noncomputable def Phi (t y : ℝ) : ℝ := F0 y + t * F2 y
noncomputable def Nu (y : ℝ) : ℝ := -457/80640 - 17/3840*y + 1/768*y^2 + 1/3840*y^3
theorem pole_poly (y : ℝ) : Phi 1 y = -59/5544 - 2239/22680*y - 1271/5670*y^2 + 1/90*y^3 + 328/945*y^4 + 59/324*y^5 := by unfold Phi F0 F2; ring
theorem equator_poly (y : ℝ) : Phi (-1/2) y = -59/5544 - 611/11340*y - 1829/22680*y^2 + 1/180*y^3 + 701/7560*y^4 + 211/4536*y^5 := by unfold Phi F0 F2; ring

/-- one sign change: once nonnegative, positive afterwards -/
theorem one_sign (a0 a1 a2 b3 b4 b5 x y : ℝ) (h0 : 0 ≤ a0) (h1 : 0 ≤ a1) (h2 : 0 ≤ a2) (k3 : 0 ≤ b3) (k4 : 0 ≤ b4) (k5 : 0 < b5)
    (hx : 0 < x) (hxy : x < y) (h : 0 ≤ -a0 - a1*x - a2*x^2 + b3*x^3 + b4*x^4 + b5*x^5) :
    0 < -a0 - a1*y - a2*y^2 + b3*y^3 + b4*y^4 + b5*y^5 := by
  have hy : 0 < y := hx.trans hxy
  have key : x^2 * (-a0 - a1*y - a2*y^2 + b3*y^3 + b4*y^4 + b5*y^5) = y^2 * (-a0 - a1*x - a2*x^2 + b3*x^3 + b4*x^4 + b5*x^5)
      + (y-x) * (a0*(x+y) + a1*x*y + b3*x^2*y^2 + b4*x^2*y^2*(x+y) + b5*x^2*y^2*(x^2+x*y+y^2)) := by ring
  have hd : 0 < y - x := by linarith
  have pos : 0 < (y-x) * (a0*(x+y) + a1*x*y + b3*x^2*y^2 + b4*x^2*y^2*(x+y) + b5*x^2*y^2*(x^2+x*y+y^2)) := by
    apply mul_pos hd; positivity
  have : 0 < x^2 * (-a0 - a1*y - a2*y^2 + b3*y^3 + b4*y^4 + b5*y^5) := by rw [key]; have := mul_nonneg (sq_nonneg y) h; linarith
  exact (pos_iff_pos_of_mul_pos this).mp (by positivity)
theorem Phi_mono {t x y : ℝ} (h1 : -1/2 ≤ t) (h2 : t ≤ 1) (hx : 0 < x) (hxy : x < y) (h : 0 ≤ Phi t x) : 0 < Phi t y := by
  have e : ∀ z, Phi t z = -(59/5544) - (223/3240+113/3780*t)*z - (1457/11340+31/324*t)*z^2 + (1/135+t/270)*z^3 + (671/3780+641/3780*t)*z^4 + (52/567+205/2268*t)*z^5 := by
    intro z; unfold Phi F0 F2; ring
  rw [e] at h ⊢
  exact one_sign _ _ _ _ _ _ x y (by norm_num) (by linarith) (by linarith) (by linarith) (by linarith) (by linarith) hx hxy h
theorem F2_pos {y : ℝ} (hy : 83/100 ≤ y) : 0 < F2 y := by
  have e : ∀ z, F2 z = -0 - 113/3780*z - 31/324*z^2 + 1/270*z^3 + 641/3780*z^4 + 205/2268*z^5 := by intro z; unfold F2; ring
  have h83 : 0 < F2 (83/100) := by unfold F2; norm_num
  rcases hy.eq_or_lt with h | h
  · rw [← h]; exact h83
  · rw [e] at h83 ⊢
    exact one_sign 0 _ _ _ _ _ (83/100) y le_rfl (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) (by norm_num) h h83.le
theorem Phi_low {t : ℝ} (h1 : -1/2 ≤ t) (h2 : t ≤ 1) : Phi t (83/100) < 0 := by unfold Phi F0 F2; norm_num; linarith
theorem Phi_high {t : ℝ} (h1 : -1/2 ≤ t) (h2 : t ≤ 1) : 0 < Phi t (11/10) := by unfold Phi F0 F2; norm_num; linarith
/-- **At every latitude the flux changes sign exactly once along the corner.** -/
theorem unique_root_every_latitude {t : ℝ} (h1 : -1/2 ≤ t) (h2 : t ≤ 1) : ∃! y : ℝ, 0 < y ∧ Phi t y = 0 := by
  have hc : Continuous (Phi t) := by unfold Phi F0 F2; fun_prop
  obtain ⟨x, hx, hx0⟩ := intermediate_value_Icc (by norm_num : (83/100:ℝ) ≤ 11/10) hc.continuousOn
    (⟨(Phi_low h1 h2).le, (Phi_high h1 h2).le⟩ : (0:ℝ) ∈ Set.Icc _ _)
  have xp : 0 < x := lt_of_lt_of_le (by norm_num) hx.1
  refine ⟨x, ⟨xp, hx0⟩, ?_⟩
  rintro y ⟨yp, hy0⟩
  rcases lt_trichotomy x y with h | h | h
  · have := Phi_mono h1 h2 xp h hx0.ge; linarith
  · exact h.symm
  · have := Phi_mono h1 h2 yp h hy0.ge; linarith
theorem root_gt {t y : ℝ} (h1 : -1/2 ≤ t) (h2 : t ≤ 1) (hy : 0 < y) (h : Phi t y = 0) : 83/100 < y := by
  by_contra hc
  rcases (not_lt.mp hc).eq_or_lt with e | l
  · rw [e] at h; linarith [Phi_low h1 h2]
  · linarith [Phi_mono h1 h2 hy l h.ge, Phi_low h1 h2]
/-- **Critical slope decreases strictly from equator (t=-1/2) to pole (t=1).** -/
theorem latitude_monotone {t1 t2 y1 y2 : ℝ} (a : -1/2 ≤ t1) (b : t1 < t2) (c : t2 ≤ 1) (p1 : 0 < y1) (p2 : 0 < y2)
    (rootOne : Phi t1 y1 = 0) (r2 : Phi t2 y2 = 0) : y2 < y1 := by
  have g1 := root_gt a (by linarith) p1 rootOne
  have hp : 0 < Phi t2 y1 := by
    have : Phi t2 y1 = Phi t1 y1 + (t2-t1)*F2 y1 := by unfold Phi; ring
    rw [this, rootOne, zero_add]; exact mul_pos (by linarith) (F2_pos g1.le)
  by_contra h
  rcases (not_lt.mp h).eq_or_lt with e | l
  · rw [e, r2] at hp; exact lt_irrefl _ hp
  · linarith [Phi_mono (by linarith) c p1 l hp.le]
/-! 40-digit brackets for y = α² -/
theorem pole_bracket40 : Phi 1 (8353153280275528342084362842707225323854/10000000000000000000000000000000000000000) < 0 ∧ 0 < Phi 1 (8353153280275528342084362842707225323855/10000000000000000000000000000000000000000) := by constructor <;> (unfold Phi F0 F2; norm_num)
theorem avg_bracket40 : Phi 0 (9011843951082821995473561641541509252916/10000000000000000000000000000000000000000) < 0 ∧ 0 < Phi 0 (9011843951082821995473561641541509252917/10000000000000000000000000000000000000000) := by constructor <;> (unfold Phi F0 F2; norm_num)
theorem equator_bracket40 : Phi (-1/2) (10009086219507962210383551913509584137707/10000000000000000000000000000000000000000) < 0 ∧ 0 < Phi (-1/2) (10009086219507962210383551913509584137708/10000000000000000000000000000000000000000) := by constructor <;> (unfold Phi F0 F2; norm_num)
theorem neutrino_bracket40 : Nu (30189221331788219386115275775192525361245/10000000000000000000000000000000000000000) < 0 ∧ 0 < Nu (30189221331788219386115275775192525361246/10000000000000000000000000000000000000000) := by constructor <;> (unfold Nu; norm_num)
/-- the equatorial critical angle is not exactly 45° -/
theorem equator_not_45 : Phi (-1/2) 1 < 0 ∧ 0 < Phi (-1/2) (1001/1000) := by constructor <;> (unfold Phi F0 F2; norm_num)
/-- between the two slopes the pole focuses while the equator defocuses, e.g. α=0.95 -/
theorem split_window : 0 < Phi 1 ((95/100)^2) ∧ Phi (-1/2) ((95/100)^2) < 0 := by constructor <;> (unfold Phi F0 F2; norm_num)
theorem Nu_mono {x y : ℝ} (hx : 0 < x) (hxy : x < y) (h : 0 ≤ Nu x) : 0 < Nu y := by
  have hy : 0 < y := hx.trans hxy
  have key : x * Nu y = y * Nu x + (y-x)*(457/80640 + 1/768*x*y + 1/3840*x*y*(x+y)) := by unfold Nu; ring
  have hd : 0 < y - x := by linarith
  have p : 0 < (y-x)*(457/80640 + 1/768*x*y + 1/3840*x*y*(x+y)) := mul_pos hd (by positivity)
  have : 0 < x * Nu y := by rw [key]; have := mul_nonneg hy.le h; linarith
  exact (pos_iff_pos_of_mul_pos this).mp hx
theorem neutrino_unique : ∃! y : ℝ, 0 < y ∧ Nu y = 0 := by
  have hc : Continuous Nu := by unfold Nu; fun_prop
  have hl : Nu 3 < 0 := by unfold Nu; norm_num
  have hr : 0 < Nu 4 := by unfold Nu; norm_num
  obtain ⟨x, hx, hx0⟩ := intermediate_value_Icc (by norm_num : (3:ℝ) ≤ 4) hc.continuousOn (⟨hl.le, hr.le⟩ : (0:ℝ) ∈ Set.Icc _ _)
  have xp : 0 < x := lt_of_lt_of_le (by norm_num) hx.1
  refine ⟨x, ⟨xp, hx0⟩, ?_⟩
  rintro y ⟨yp, hy0⟩
  rcases lt_trichotomy x y with h | h | h
  · have := Nu_mono xp h hx0.ge; linarith
  · exact h.symm
  · have := Nu_mono yp h hy0.ge; linarith
/-- close to the corner the d⁶ neutrino term fixes the sign, whatever the d¹⁰ graviton–photon term is -/
theorem neutrino_dominates (A B : ℝ) (hA : A < 0) : ∃ d0 > 0, ∀ d, 0 < d → d < d0 → 3*A*d^6 + B*d^10 < 0 := by
  refine ⟨min 1 (-A/(abs B+1)), lt_min one_pos (div_pos (by linarith) (by positivity)), ?_⟩
  intro d hd h
  have h1 : d < 1 := h.trans_le (min_le_left _ _)
  have h2 : d*(abs B+1) < -A := (lt_div_iff₀ (by positivity)).mp (h.trans_le (min_le_right _ _))
  have h4 : d^4 ≤ d := by nlinarith [pow_le_one₀ hd.le h1.le (n:=3), pow_pos hd 3]
  have h5 : B*d^4 ≤ abs B*d := by
    calc B*d^4 ≤ abs B*d^4 := by exact mul_le_mul_of_nonneg_right (le_abs_self B) (by positivity)
      _ ≤ abs B*d := mul_le_mul_of_nonneg_left h4 (abs_nonneg B)
  have h6 : 3*A + B*d^4 < 0 := by nlinarith
  have : 3*A*d^6 + B*d^10 = d^6*(3*A + B*d^4) := by ring
  rw [this]; exact mul_neg_of_pos_of_neg (by positivity) h6
theorem triangle_ratio (a d Q y : ℝ) (hy : 0 ≤ y) (hd : d^2 = 1 - Q^2 - a^2) (ha : a^2 = y * d^2) :
    a^2 = y/(1+y) * (1 - Q^2) := by
  have h : (1:ℝ) + y ≠ 0 := by positivity
  have e : 1 - Q^2 = d^2*(1+y) := by linarith
  rw [e, ha]; field_simp
end KNCone

#print axioms KNCone.coeff_average
#print axioms KNCone.coeff_pole
#print axioms KNCone.coeff_equator
#print axioms KNCone.coeff_neutrino
#print axioms KNCone.pole_poly
#print axioms KNCone.equator_poly
#print axioms KNCone.one_sign
#print axioms KNCone.Phi_mono
#print axioms KNCone.F2_pos
#print axioms KNCone.Phi_low
#print axioms KNCone.Phi_high
#print axioms KNCone.unique_root_every_latitude
#print axioms KNCone.root_gt
#print axioms KNCone.latitude_monotone
#print axioms KNCone.pole_bracket40
#print axioms KNCone.avg_bracket40
#print axioms KNCone.equator_bracket40
#print axioms KNCone.neutrino_bracket40
#print axioms KNCone.equator_not_45
#print axioms KNCone.split_window
#print axioms KNCone.Nu_mono
#print axioms KNCone.neutrino_unique
#print axioms KNCone.neutrino_dominates
#print axioms KNCone.triangle_ratio
