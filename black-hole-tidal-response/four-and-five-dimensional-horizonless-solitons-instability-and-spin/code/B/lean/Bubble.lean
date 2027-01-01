import Families
open Real Filter Topology
namespace Bubble
noncomputable section

def critical : ℝ := √(4+√17)
def f (x : ℝ) := 2*x*(x^2-3)/(3*x^2-1)^2

theorem critical_sq : critical^2 = 4+√17 := by unfold critical; rw [sq_sqrt (by positivity)]

theorem critical_eq : critical^4-8*critical^2-1 = 0 := by
  rw [show critical^4 = (critical^2)^2 by ring, critical_sq]
  nlinarith [sq_sqrt (by norm_num : (0:ℝ) ≤ 17)]

theorem critical_box : 28501062481/10^10 < critical ∧ critical < 28501062482/10^10 := by
  have h := sq_sqrt (by norm_num : (0:ℝ) ≤ 17)
  have hc : 0 < critical := by unfold critical; positivity
  have hh := critical_sq
  have h1 : (28501062481/10^10:ℝ)^2-4 < √17 := by nlinarith [sqrt_nonneg 17]
  have h2 : √17 < (28501062482/10^10:ℝ)^2-4 := by nlinarith
  constructor <;> nlinarith

theorem critical_range : 8 < critical^2 ∧ critical^2 < 25/3 := by
  obtain ⟨hl,hu⟩ := critical_box
  constructor <;> nlinarith

theorem critical_decimal : 53472725/10^9 < f critical ∧ f critical < 53472726/10^9 := by
  obtain ⟨hl,hu⟩ := critical_box
  have hc : 0 < critical := by linarith
  have h1 := critical_range.1
  have hd : 0 < 3*critical^2-1 := by linarith
  have h2 : 0 < critical^2-3 := by linarith
  have h3 : 0 < 3*(28501062481/10^10:ℝ)^2-1 := by norm_num
  have h4 : 0 < (28501062481/10^10:ℝ)^2-3 := by norm_num
  unfold f
  constructor
  · apply lt_of_lt_of_le (b := 2*(28501062481/10^10)*((28501062481/10^10)^2-3)/(3*(28501062482/10^10)^2-1)^2)
    · norm_num
    · gcongr
  · apply lt_of_le_of_lt (b := 2*(28501062482/10^10)*((28501062482/10^10)^2-3)/(3*(28501062481/10^10)^2-1)^2)
    · gcongr
    · norm_num

theorem critical_factor (b z : ℝ) (he : b^4-8*b^2-1 = 0) :
    2*b*(b^2-3)*(3*z^2-1)^2-2*z*(z^2-3)*(3*b^2-1)^2 =
    (z-b)^2*(18*b*(b^2-3)*z^2+(48*b^2+16)*z+b*(50-6*b^2)) := by
  linear_combination (6*(z-b)*(3*b^2-1)+18*(z-b)^2*(z+b))*he

theorem critical_max (z : ℝ) (hz : 0 < z) (he : 1 < 3*z^2) : f z ≤ f critical := by
  have hb : 0 < critical := by unfold critical; positivity
  obtain ⟨hl,hu⟩ := critical_range
  have h : 0 < critical^2-3 := by linarith
  have h' : 0 < 50-6*critical^2 := by linarith
  unfold f
  rw [div_le_div_iff₀ (pow_pos (by linarith) 2) (pow_pos (by linarith) 2)]
  apply sub_nonneg.mp
  rw [critical_factor critical z critical_eq]; positivity

theorem sum_cot (a b c z : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hz : 3*z^2 = a*b+a*c+b*c) : 3*z ≤ a+b+c := by
  apply le_of_sq_le_sq _ (by positivity)
  nlinarith [sq_nonneg (a-b), sq_nonneg (a-c), sq_nonneg (b-c)]

theorem prod_cot (a b c z : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hz : 3*z^2 = a*b+a*c+b*c) (hz0 : 0 < z) : a*b*c ≤ z^3 := by
  have h := Families.triple_mean (a*b) (a*c) (b*c) (by positivity) (by positivity) (by positivity)
  rw [← hz] at h
  apply le_of_sq_le_sq _ (by positivity)
  linarith

theorem quadrupole (M D j C : ℝ) (hm : M ≠ 0) (hj : j ≠ 0)
    (hd : D^2 = M^2+j*C-j^2) : -(M-D^2/M)*M/j^2 = C/j-1 := by
  rw [hd]; field_simp; ring

theorem kerr_current (j C : ℝ) (hj : 0 < j) (hk : C/j-1 = 1) : C = 2*j := by
  rw [sub_eq_iff_eq_add, div_eq_iff hj.ne'] at hk; linarith

/-- Sharp at a=b=c=critical. -/
theorem kerr_bound (a b c M j : ℝ) (ha : 0 < a) (hb : 0 < b) (hc : 0 < c)
    (hm : 0 < M) (hj : 0 < j) (he : 2*M = a*b+a*c+b*c-1)
    (hk : (a*b*c-(a+b+c))/j-1 = 1) : j/M^2 ≤ f critical := by
  have h := kerr_current _ _ hj hk
  let z := √((a*b+a*c+b*c)/3)
  have hz0 : 0 < z := by unfold z; positivity
  have hz : 3*z^2 = a*b+a*c+b*c := by unfold z; rw [sq_sqrt (by positivity)]; ring
  have h1 := sum_cot a b c z ha hb hc hz
  have h2 := prod_cot a b c z ha hb hc hz hz0
  refine le_trans ?_ (critical_max z hz0 (by linarith))
  unfold f
  rw [show 3*z^2-1 = 2*M by linarith, mul_pow]
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have g : 4*j ≤ 2*z*(z^2-3) := by linarith
  nlinarith [mul_le_mul_of_nonneg_right g (sq_nonneg M)]

theorem kerr_equality (b : ℝ) (h : 3 < b^2) :
    ((b^3-3*b)/2)/((3*b^2-1)/2)^2 = f b := by
  have : 0 < 3*b^2-1 := by linarith
  unfold f; field_simp

theorem kerr_feasible (b : ℝ) (hb : 0 < b) (h : 3 < b^2) :
    0 < (b^3-3*b)/2 ∧ (b^3-3*b)/((b^3-3*b)/2)-1 = 1 := by
  have hp : 0 < b^3-3*b := by nlinarith [mul_pos hb (sub_pos.mpr h)]
  constructor
  · positivity
  · field_simp; ring

theorem pair_gap (a b c M j D : ℝ) (hm : 2*M = a*b+a*c+b*c-1)
    (hd : D^2 = M^2+j*(a*b*c-(a+b+c))-j^2) :
    (M+j*a)^2-D^2 = j*(1+a^2)*(j+b+c) := by
  linear_combination (j*a)*hm - hd

theorem pair_required (a b c M j D : ℝ) (hm : 2*M = a*b+a*c+b*c-1) (hj : 0 < j)
    (hd : D^2 = M^2+j*(a*b*c-(a+b+c))-j^2) (he : |D| ≤ M+j*a) :
    0 ≤ j+b+c := by
  have hs := pow_le_pow_left₀ (abs_nonneg D) he 2
  rw [sq_abs] at hs
  have ht := sub_nonneg.mpr hs
  rw [pair_gap a b c M j D hm hd] at ht
  exact nonneg_of_mul_nonneg_right ht (by positivity)

theorem outer_exclusion (a b c M j : ℝ) (hab : a ≤ b) (hbc : b ≤ c) (hs : b+c < 0)
    (hm : 2*M = a*b+a*c+b*c-1) (hn : 0 ≤ j+a+b) : M+j*a < 0 := by
  have ha : a < 0 := by linarith
  have hx := mul_nonpos_of_nonpos_of_nonneg ha.le hn
  have hy := mul_nonpos_of_nonpos_of_nonneg (by linarith : a+b ≤ 0) (sub_nonneg.mpr hbc)
  have hz := mul_nonneg (by linarith : 0 ≤ b-a) (by linarith : 0 ≤ -b-a)
  nlinarith [sq_nonneg a]

theorem cone_gap (a b c M j D : ℝ) (hm : 2*M = a*b+a*c+b*c-1)
    (hd : D^2 = M^2+j*(a*b*c-(a+b+c))-j^2) :
    (M+j*(a+b+c))^2-D^2 =
    j*((a+b)*(a+c)*(b+c))+j^2*(1+(a+b+c)^2) := by
  linear_combination (j*(a+b+c))*hm - hd

theorem good_cone (a b c M j D : ℝ) (hm : 2*M = a*b+a*c+b*c-1)
    (hd : D^2 = M^2+j*(a*b*c-(a+b+c))-j^2)
    (hab : 0 < a+b) (hac : 0 < a+c) (hbc : 0 < b+c) (hj : 0 < j) (hp : 0 < M) :
    |D| < M+j*(a+b+c) := by
  have h := cone_gap a b c M j D hm hd
  have h0 : 0 < j*((a+b)*(a+c)*(b+c))+j^2*(1+(a+b+c)^2) := by positivity
  have h1 : 0 < a+b+c := by linarith
  have h2 : 0 < M+j*(a+b+c) := by positivity
  nlinarith [sq_abs D, abs_nonneg D]

def W (r x M D j E : ℝ) :=
  (r^2-x^2)*(r^2-x^2+4*M*r+4*D*x+4*j*E+4*j^2)-4*j^2*(r-1)^2

theorem twist_factor (r x M D j E : ℝ) :
    W r x M D j E*(r+1)-4*j^2*(1-x^2)*(r-1) =
    (r^2-x^2)*((r+1)*(r^2-x^2+4*M*r+4*D*x+4*j*E)+8*j^2) := by
  unfold W; ring

theorem exterior (r x M D j E : ℝ) (hr : 1 ≤ r) (hx : |x| ≤ 1) (hg : 0 < r^2-x^2)
    (hM : 0 < M) (h : |D| < M+j*E) :
    0 < W r x M D j E ∧ 4*j^2*(1-x^2)*(r-1) < W r x M D j E*(r+1) := by
  have hp : 0 < r+1 := by linarith
  have hm : |D*x| ≤ |D| := by rw [abs_mul]; simpa using mul_le_mul_of_nonneg_left hx (abs_nonneg D)
  have hk : 0 < r^2-x^2+4*M*r+4*D*x+4*j*E := by
    nlinarith [neg_le_abs (D*x), mul_le_mul_of_nonneg_left hr hM.le]
  have hg' : 4*j^2*(1-x^2)*(r-1) < W r x M D j E*(r+1) := by
    apply sub_pos.mp; rw [twist_factor]; positivity
  have hy : 0 ≤ 1-x^2 := by nlinarith [sq_abs x, abs_nonneg x]
  have hz : 0 ≤ r-1 := by linarith
  exact ⟨pos_of_mul_pos_left (lt_of_le_of_lt (by positivity) hg') hp.le, hg'⟩

def mass (y : ℝ) := (y^2-3)*(3*y^2-1)/(8*y^2)
def spin (y : ℝ) := (y^2-3)^2/(8*y)
def cotPhi (y : ℝ) := (y^2-1)/(2*y)
def ratio (y : ℝ) := 8*y^3/(3*y^2-1)^2

theorem branch_positive (y : ℝ) (hy : √3 < y) : 0 < mass y ∧ 0 < spin y ∧ 0 < cotPhi y := by
  have hp : 0 < y := lt_trans (by positivity) hy
  have h : 0 < y^2-3 := by nlinarith [sq_sqrt (by norm_num : (0:ℝ) ≤ 3), sqrt_nonneg 3]
  have h' : 0 < 3*y^2-1 := by linarith
  have h'' : 0 < y^2-1 := by linarith
  unfold mass spin cotPhi; exact ⟨by positivity, by positivity, by positivity⟩

theorem branch_mass (y : ℝ) (hy : 0 < y) : 2*mass y = 3*cotPhi y^2-1 := by
  unfold mass cotPhi; field_simp; ring

theorem branch_dipole (y : ℝ) (hy : 0 < y) :
    mass y^2+spin y*(cotPhi y^3-3*cotPhi y)-spin y^2 = 0 := by
  unfold mass spin cotPhi; field_simp; ring

theorem branch_ratio (y : ℝ) (hy : √3 < y) : spin y/(mass y)^2 = ratio y := by
  have hp : 0 < y := lt_trans (by positivity) hy
  have h : 0 < y^2-3 := by nlinarith [sq_sqrt (by norm_num : (0:ℝ) ≤ 3), sqrt_nonneg 3]
  have h' : 0 < 3*y^2-1 := by linarith
  unfold spin mass ratio; field_simp

theorem branch_strict (y : ℝ) (hy : √3 < y) : ratio y < 3*√3/8 := by
  have h : √3^2 = 3 := sq_sqrt (by norm_num)
  have hp : 0 < √3 := by positivity
  have ht : 0 < y-√3 := by linarith
  have hv : 0 < 3*y^2-1 := by nlinarith
  unfold ratio
  rw [div_lt_div_iff₀ (by positivity) (by norm_num)]
  have hs : 3*√3*(3*y^2-1)^2-8*y^3*8 =
      (y-√3)*(27*√3*y^3+17*y^2-√3*y-3) := by
    linear_combination (27*y^3-y)*h
  have hk : 0 < 27*√3*y^3+17*y^2-√3*y-3 := by
    have := mul_pos (mul_pos hp (by linarith : 0 < y)) hv
    nlinarith
  nlinarith [mul_pos ht hk]

theorem branch_limit : Tendsto ratio (𝓝[>] (√3)) (𝓝 (3*√3/8)) := by
  have h : √3^2 = 3 := sq_sqrt (by norm_num)
  have hn : (3*√3^2-1)^2 ≠ 0 := by rw [h]; norm_num
  have hc : ContinuousAt ratio (√3) := by unfold ratio; fun_prop (disch := assumption)
  have hv : ratio (√3) = 3*√3/8 := by
    unfold ratio; rw [h, pow_succ, h]; ring
  rw [← hv]
  exact hc.continuousWithinAt.tendsto

theorem branch_sup : IsLUB (ratio '' Set.Ioi (√3)) (3*√3/8) := by
  constructor
  · rintro _ ⟨y,hy,rfl⟩; exact (branch_strict y hy).le
  · intro b hb
    apply le_of_tendsto branch_limit
    filter_upwards [self_mem_nhdsWithin] with y hy
    exact hb ⟨y,hy,rfl⟩

theorem branch_regular (y r x : ℝ) (hy : √3 < y) (hr : 1 ≤ r) (hx : |x| ≤ 1)
    (hg : 0 < r^2-x^2) :
    0 < W r x (mass y) 0 (spin y) (3*cotPhi y) ∧
    4*(spin y)^2*(1-x^2)*(r-1) < W r x (mass y) 0 (spin y) (3*cotPhi y)*(r+1) := by
  obtain ⟨hm,hj,hk⟩ := branch_positive y hy
  exact exterior _ _ _ _ _ _ hr hx hg hm (by rw [abs_zero]; positivity)

theorem exact_charges : mass (7/4) = 131/6272 ∧ spin (7/4) = 1/3584 ∧ cotPhi (7/4) = 33/56 := by
  norm_num [mass, spin, cotPhi]

theorem exact_kappa : -(mass (7/4))^2/(spin (7/4))^2 = -274576/49 := by
  norm_num [mass, spin]

theorem exact_field (r x : ℝ) :
    W r x (mass (7/4)) 0 (spin (7/4)) (3*cotPhi (7/4)) = MB.W r x := by
  unfold W mass spin cotPhi MB.W; ring

end
end Bubble
