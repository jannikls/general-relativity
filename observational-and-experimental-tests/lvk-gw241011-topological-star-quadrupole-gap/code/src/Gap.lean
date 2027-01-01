import Mathlib

/-! Observable algebra. Input multipoles and the PN model are hypotheses/definitions. -/
namespace Cap
noncomputable section
def K (x : ℝ) := -((1-x)*(1+2*x)^2)/(4*x^3)
def D (x : ℝ) := K x - 1
def F (z : ℝ) := (z^3 + 3*z^2)/4
def mass (b s : ℝ) := (b+2*s)/4
def j2 (b s : ℝ) := s^3/(4*(b-s))
def shape (x : ℝ) := (1+2*x)^2*(1-x)

theorem mass_pos {b s : ℝ} (hb : 0 < b) (hs : 0 < s) : 0 < mass b s := by
  unfold mass
  positivity
theorem spin_pos {b s : ℝ} (hs : 0 < s) (h : s < b) : 0 < j2 b s := by
  unfold j2
  exact div_pos (by positivity) (mul_pos (by norm_num) (sub_pos.mpr h))
theorem moment_to_K {b s : ℝ} (hb : 0 < b) (hs : 0 < s) (h : s < b) :
    -(mass b s)^2 / j2 b s = K (s/b) := by
  have hn : b-s ≠ 0 := (sub_pos.mpr h).ne'
  unfold K mass j2
  field_simp
theorem exact_sign {M J a : ℝ} (hm : 0 < M) (hj : J ≠ 0) (ha : 0 < a) :
    -(a*M)*M/J^2 < 0 := by
  rw [neg_mul, neg_div]
  exact neg_neg_of_pos (by positivity)
theorem ratio_domain {b s : ℝ} (hs : 0 < s) (h : s < b) : s/b ∈ Set.Ioo (0:ℝ) 1 :=
  ⟨div_pos hs (hs.trans h), (div_lt_one (hs.trans h)).mpr h⟩
theorem shape_expand (x : ℝ) : shape x = 1+3*x-4*x^3 := by unfold shape; ring
theorem shape_max (x : ℝ) : 2-shape x = (1+x)*(2*x-1)^2 := by rw [shape_expand]; ring
theorem circle_bound {x : ℝ} (h : 0 < x) : shape x ≤ 2 := by
  apply sub_nonneg.mp
  rw [shape_max]
  positivity
theorem circle_peak {x : ℝ} (h : 0 < x) : shape x = 2 ↔ x = 1/2 := by
  constructor
  · intro hx
    have H := shape_max x
    rw [hx, sub_self, eq_comm, mul_eq_zero] at H
    rcases H with H|H
    · linarith
    · have h0 := sq_eq_zero_iff.mp H
      linarith
  · rintro rfl
    norm_num [shape]
theorem K_negative {x : ℝ} (hx : 0 < x) (h : x < 1) : K x < 0 := by
  have hp := sub_pos.mpr h
  unfold K
  rw [neg_div]
  exact neg_neg_of_pos (by positivity)
theorem gap {x : ℝ} (hx : 0 < x) (h : x < 1) : D x < -1 := by
  unfold D
  linarith [K_negative hx h]
theorem separation {x : ℝ} (hx : 0 < x) (h : x < 1) : 1 < |D x| := by
  have hd := gap hx h
  rw [abs_of_neg (by linarith : D x < 0)]
  linarith
theorem delta_reduced {x : ℝ} (h : 0 < x) : D x = -(1+3*x)/(4*x^3) := by
  unfold D K
  field_simp
  ring
theorem reciprocal {x : ℝ} (h : 0 < x) : D x = -F (1/x) := by
  rw [delta_reduced h]
  unfold F
  field_simp
theorem cubic_difference (u v : ℝ) :
    F v - F u = (v-u)*(v^2+v*u+u^2+3*(v+u))/4 := by unfold F; ring
theorem cubic_monotone {u v : ℝ} (h : 0 < u) (hu : u < v) : F u < F v := by
  have hv := h.trans hu
  have hp := sub_pos.mpr hu
  apply sub_pos.mp
  rw [cubic_difference]
  positivity
theorem increasing {x y : ℝ} (hx : 0 < x) (h : x < y) : D x < D y := by
  rw [reciprocal hx, reciprocal (hx.trans h), neg_lt_neg_iff]
  exact cubic_monotone (one_div_pos.mpr (hx.trans h)) (one_div_lt_one_div_of_lt hx h)
theorem common_implies_equal {x y : ℝ} (hx : 0 < x) (hy : 0 < y)
    (e : D x = D y) : x = y := by
  rcases lt_trichotomy x y with h|h|h
  · exact False.elim ((increasing hx h).ne e)
  · exact h
  · exact False.elim ((increasing hy h).ne e.symm)
theorem same_circle_mass {x y m n r : ℝ} (hx : 0 < x) (hy : 0 < y)
    (hm : 0 < m) (hn : 0 < n) (e : D x = D y)
    (h1 : 64*m^2 = r^2*shape x) (h2 : 64*n^2 = r^2*shape y) : m = n := by
  rw [common_implies_equal hx hy e] at h1
  nlinarith
theorem endpoint : D 1 = -1 := by norm_num [D, K]
theorem endpoint_limit : Filter.Tendsto D (nhdsWithin 1 (Set.Iio 1)) (nhds (-1)) := by
  rw [← endpoint]
  apply ContinuousAt.continuousWithinAt
  unfold D K
  fun_prop (disch := norm_num)
theorem cut {x t : ℝ} (hx : 0 < x) :
    D x < -t ↔ 4*t*x^3 < 1+3*x := by
  rw [delta_reduced hx, div_lt_iff₀ (by positivity : 0 < 4*x^3)]
  constructor <;> intro H <;> linarith
theorem lower_unbounded {t : ℝ} (h : 1 < t) :
    D (1/(4*t)) < -t := by
  have ht : 0 < t := by linarith
  rw [reciprocal (by positivity : 0 < 1/(4*t)), one_div_one_div, neg_lt_neg_iff]
  unfold F
  have h2 : t < t^2 := by nlinarith
  nlinarith [show 0 < t^3 by positivity]
theorem covers {t : ℝ} (ht : 1 < t) :
    ∃ x ∈ Set.Ioo (0 : ℝ) 1, D x = -t := by
  let a := 1/(4*t)
  have h : 0 < t := by linarith
  have ha : 0 < a := by unfold a; positivity
  have hb : a < 1 := (div_lt_one (by positivity : (0:ℝ) < 4*t)).mpr (by linarith)
  have hc : ContinuousOn D (Set.Icc a 1) := by
    intro x hx
    have hxp := ha.trans_le hx.1
    apply ContinuousAt.continuousWithinAt
    unfold D K
    fun_prop (disch := positivity)
  have hu : -t < D 1 := by rw [endpoint]; linarith
  obtain ⟨x,hx,e⟩ := intermediate_value_Icc hb.le hc
    (show -t ∈ Set.Icc (D a) (D 1) from ⟨(lower_unbounded ht).le, hu.le⟩)
  refine ⟨x, ⟨ha.trans_le hx.1, lt_of_le_of_ne hx.2 ?_⟩, e⟩
  rintro rfl
  exact hu.ne e.symm
theorem half : D (1/2) = -5 := by norm_num [D,K]
theorem photon_edge : D (2/3) = -81/32 := by norm_num [D,K]
theorem support_left : D (1/12) < -500 := by norm_num [D,K]
theorem support_right : -500 < D (1/11) := by norm_num [D,K]
theorem photon_deficit {x : ℝ} (hx : 0 < x) (h : x < 1) :
    2*x/(1+2*x) < 2/3 := by
  rw [div_lt_div_iff₀ (by positivity : 0 < 1+2*x) (by norm_num : (0:ℝ) < 3)]
  linarith
theorem photon_growth {x y : ℝ} (hx : 0 < x) (h : x < y) :
    2*x/(1+2*x) < 2*y/(1+2*y) := by
  have hy := hx.trans h
  rw [div_lt_div_iff₀ (by positivity : 0 < 1+2*x) (by positivity : 0 < 1+2*y)]
  linarith

/- Two centres. e is the infinitesimal external field coefficient. -/
def bw (w : ℝ) := -(w^4)/16
def bwRatio (t : ℝ) := 4*(3*t^2+1)/(9*t^2*(t^2-1))
theorem shift {d a : ℝ} (eq : a+d^3/4 = 0) : a = -d^3/4 := by linarith
theorem induced (M d : ℝ) : M*d/2 * (-d^3/4) = -(M*d^4)/8 := by ring
theorem bw_normalize {M : ℝ} (h : 0 < M) (d : ℝ) :
    (-(M*d^4)/8)/(2*M^5) = bw (d/M) := by
  unfold bw
  field_simp
  ring
theorem bw_moment (w : ℝ) : bw w = -((w^2/4)^2) := by unfold bw; ring
theorem bw_sign {w : ℝ} (hw : 0 < w) : bw w < 0 := by
  unfold bw
  rw [neg_div]
  exact neg_neg_of_pos (by positivity)
theorem bw_merge : bw 0 = 0 := by norm_num [bw]
theorem pair_positive {t : ℝ} (ht : 1 < t) : 0 < bwRatio t := by
  have hp : 0 < t^2-1 := by nlinarith
  have hp' : 0 < t := by linarith
  unfold bwRatio
  positivity
theorem pair_example : bwRatio 2 = 13/27 := by norm_num [bwRatio]
theorem pair_love : bw (bwRatio 2) = -28561/8503056 := by norm_num [bwRatio,bw]
theorem pair_apparent {w c : ℝ} (h : 0 < w) (hc : c ≠ 0) :
    -(w^2/4)/c^2 < 0 := by
  rw [neg_div]
  exact neg_neg_of_pos (by positivity)

/- TaylorF2. u,v denote signed mass-weighted spins in Q. -/
def Q (u v d e : ℝ) := -50*(u^2*d+v^2*e)
def psiQ (u v d e nu z : ℝ) := 3*Q u v d e/(128*nu*z)
theorem symmetric (u v s a : ℝ) :
    Q u v (s+a) (s-a) = -50*((u^2+v^2)*s+(u^2-v^2)*a) := by unfold Q; ring
theorem aligned_common (u v d : ℝ) : Q u v d d = -50*(u^2+v^2)*d := by unfold Q; ring
theorem spin_blind (d e : ℝ) : Q 0 0 d e = 0 := by simp [Q]
theorem kerr_base (u v : ℝ) : Q u v 0 0 = 0 := by simp [Q]
theorem one_body (u v d : ℝ) : Q u v d 0 = -50*u^2*d := by unfold Q; ring
theorem exchange (u v d e : ℝ) : Q u v d e = Q v u e d := by unfold Q; ring
theorem spin_flip (u v d e : ℝ) : Q (-u) v d e = Q u v d e := by simp [Q]
theorem weighted (u v d e : ℝ) (h : 0 < u^2+v^2) :
    Q u v d e = Q u v ((u^2*d+v^2*e)/(u^2+v^2)) ((u^2*d+v^2*e)/(u^2+v^2)) := by
  rw [aligned_common]
  unfold Q
  field_simp
theorem phase_floor {u v d e : ℝ} (hd : d < -1) (he : e < -1)
    (h : 0 < u^2+v^2) : 50*(u^2+v^2) < Q u v d e := by
  unfold Q
  rcases lt_or_eq_of_le (sq_nonneg u) with hu|hu
  · nlinarith [mul_lt_mul_of_pos_left hd hu, mul_le_mul_of_nonneg_left he.le (sq_nonneg v)]
  · have hv : 0 < v^2 := by linarith
    rw [← hu] at *
    nlinarith [mul_lt_mul_of_pos_left he hv]
theorem phase_positive {u v x y nu z : ℝ} (hx : 0 < x) (h1 : x < 1)
    (hy : 0 < y) (h2 : y < 1) (hs : 0 < u^2+v^2) (hn : 0 < nu) (hz : 0 < z) :
    0 < psiQ u v (D x) (D y) nu z := by
  have hp : 0 < Q u v (D x) (D y) := lt_trans (by positivity) (phase_floor (gap hx h1) (gap hy h2) hs)
  unfold psiQ
  positivity
theorem Q_2pn (u v d e nu z : ℝ) (hz : 0 < z) (hn : 0 < nu) :
    3/(128*nu*z^5)*(Q u v d e*z^4) = psiQ u v d e nu z := by
  unfold psiQ
  field_simp

def heat (h g so nu z l : ℝ) :=
  3/(128*nu)*(-10/9*h*(3*l+1)-5/168*z^2*h*(952*nu+995)+5/9*z^3*(3*l-1)*(-4*g+h*so))
def reduced (h g so nu z l : ℝ) :=
  3/(128*nu)*(-10/3*h*l-5/168*z^2*h*(952*nu+995)+5/3*z^3*l*(-4*g+h*so))
theorem inner_power (w k : ℝ) (h : k = 0) : w*k = 0 := by simp [h]
theorem ratio_off_zero (f r : ℝ) (h : f = 0) (_hr : r ≠ 0) : f/r = 0 := by simp [h]
theorem conversion : ((2:ℝ)*(16/15))/6 = 16/45 := by norm_num
theorem cap_heat (so nu z l : ℝ) : heat 0 0 so nu z l = 0 := by simp [heat]
theorem scale_heat (p h g so nu z l : ℝ) : heat (p*h) (p*g) so nu z l =
    p*heat h g so nu z l := by unfold heat; ring
theorem removed (h g so nu z l : ℝ) :
    heat 0 0 so nu z l - heat h g so nu z l = -heat h g so nu z l := by simp [cap_heat]
theorem clocks (h g so nu z l : ℝ) :
    heat h g so nu z l - reduced h g so nu z l =
    3/(128*nu)*(-10/9*h-5/9*z^3*(-4*g+h*so)) := by unfold heat reduced; ring
theorem spinless (u v nu z l : ℝ) :
    heat 0 (2*(u^4+v^4)) 0 nu z l =
    3/(128*nu)*(40/9)*(u^4+v^4)*z^3*(1-3*l) := by unfold heat; ring
theorem h0_match (u v : ℝ) : (25/2:ℝ)*(16/45*(u^4+v^4)) = 40/9*(u^4+v^4) := by ring
theorem h0_equal : (16/45:ℝ)*((1/2)^4+(1/2)^4) = 2/45 := by norm_num
theorem spin25_match (a : ℝ) : 25/4*(-(8/45)*a) = -10/9*a := by ring
theorem anti_equal (z a : ℝ) : z^3*a*(1+3*a^2)+z^3*(-a)*(1+3*(-a)^2) = 0 := by ring
theorem heating_log (h : ℝ) : -10/9*h*3 = -10/3*h := by ring

/- Statistical identities and the local Fisher geometry. -/
theorem prior_odds : ((500:ℝ)-1)/(500+1) = 499/501 := by norm_num
theorem branch_evidence {p b : ℝ} (hp : 0 < p) (b0 : 0 < b) :
    b / (p / (499/1000)) = b*(499/1000)/p := by field_simp
theorem sharp_sigma {s : ℝ} (hs : 0 < s) (h : 3*s ≤ 1) {d : ℝ} (hd : d < -1) :
    3 < -d/s := by rw [lt_div_iff₀ hs]; linarith
theorem joint_distance (a b c d : ℝ) (ha : 0 < a) :
    a*d^2 - 2*b*d+c = a*(d-b/a)^2 + (c-b^2/a) := by field_simp; ring
theorem determinant_floor {a b c : ℝ} (ha : 0 < a) (h : b^2 < a*c) :
    0 < c-b^2/a := by rw [sub_pos, div_lt_iff₀ ha]; linarith

theorem odd_partner {M J : ℝ} (hj : J ≠ 0) (a : ℝ) :
    -(a*J)*M^2/J^3 = -(a*M)*M/J^2 := by field_simp
theorem translate (m n z w : ℝ) :
    m*(z-w)^2+n*(-z-w)^2 = (m+n)*(z^2+w^2)-2*(m-n)*z*w := by ring
theorem mass_center (m n z : ℝ) (h : 0 < m+n) :
    m*(z-(m-n)*z/(m+n))+n*(-z-(m-n)*z/(m+n)) = 0 := by field_simp; ring
theorem central_quad (m n z : ℝ) (h : 0 < m+n) :
    m*(z-(m-n)*z/(m+n))^2+n*(-z-(m-n)*z/(m+n))^2 =
    4*m*n*z^2/(m+n) := by field_simp; ring
theorem cm_factor : 1-((1/13-17/13)/(1/13+17/13):ℝ)^2 = 17/81 := by norm_num
def apparent (t : ℝ) :=
  (3*t^2+1)*(3*t^2-9*t+4)*(3*t^2+9*t+4)/(27*t^2*(t^2-1)^2)
theorem apparent_two : apparent 2 = -221/243 := by norm_num [apparent]
theorem apparent_three : 0 < apparent 3 := by norm_num [apparent]
theorem apparent_sign {t : ℝ} (h : 1 < t) :
    apparent t < 0 ↔ 3*t^2-9*t+4 < 0 := by
  have hp : 0 < t := by linarith
  have hq : 0 < t^2-1 := by nlinarith
  unfold apparent
  rw [div_lt_iff₀ (by positivity), zero_mul]
  constructor
  · intro hn
    by_contra! hnn
    exact (not_lt.mpr (by positivity)) hn
  · intro hn
    exact mul_neg_of_neg_of_pos (mul_neg_of_pos_of_neg (by positivity) hn) (by positivity)
theorem stable_slice {x : ℝ} (h : 1/2 < x) (hu : x < 1) :
    D x ∈ Set.Ioo (-5:ℝ) (-1) := by
  exact ⟨half ▸ increasing (by norm_num) h, gap (by linarith) hu⟩
theorem cap_area_bound {x : ℝ} (h : 0 < x) (hu : x ≤ 2/3) : 1 < shape x := by
  rw [shape_expand]
  have hi : 0 < 3-4*x^2 := by nlinarith
  nlinarith [mul_pos h hi]
end
end Cap
