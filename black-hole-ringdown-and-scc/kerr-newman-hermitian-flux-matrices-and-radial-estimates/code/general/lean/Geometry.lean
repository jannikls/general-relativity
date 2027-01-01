import MatrixFlux
namespace KN
noncomputable section
set_option maxHeartbeats 1500000

def skew (a Q m w r : ℝ) := (r-1)*moment a m w r - 2*r*w*del a Q r
def pot (a Q m w k r : ℝ) := (moment a m w r)^2 - k*del a Q r
def slope (a m w k r : ℝ) := 4*r*w*moment a m w r - 2*(r-1)*k
def horizon (a Q : ℝ) := 1+Real.sqrt (1-a^2-Q^2)
def freq (a Q : ℝ) := a/((horizon a Q)^2+a^2)
def trap (s x : ℝ) := x^2-1-2*s^2-2*s^2/x
variable {a Q m w k s r : ℝ}

theorem delta_split (hs : s^2=1-a^2-Q^2) (r : ℝ) :
    del a Q r = (r-1-s)*(r-1+s) := by
  unfold del
  linear_combination hs

theorem delta_horizon (hs : s^2=1-a^2-Q^2) : del a Q (1+s) = 0 := by
  rw [delta_split hs]
  ring

theorem exterior_pos (hs : 0 ≤ s) (hr : 1+s < r) : 1 < r := by linarith

theorem delta_positive (hs : s^2=1-a^2-Q^2) (hs0 : 0 ≤ s) (hr : 1+s < r) :
    0 < del a Q r := by
  rw [delta_split hs]
  exact mul_pos (by linarith) (by linarith)

theorem subext_sqrt (ha : a^2+Q^2<1) : 0 < Real.sqrt (1-a^2-Q^2) := by
  exact Real.sqrt_pos.2 (by linarith)

theorem subext_sq (ha : a^2+Q^2<1) : Real.sqrt (1-a^2-Q^2) ^ 2 = 1-a^2-Q^2 :=
  Real.sq_sqrt (by linarith)

theorem horizon_gt_one (ha : a^2+Q^2<1) : 1 < horizon a Q := by
  unfold horizon
  linarith [subext_sqrt ha]

theorem area_pos (ha : a^2+Q^2<1) : 0 < (horizon a Q)^2+a^2 := by
  have hh : 0 < horizon a Q := by linarith [horizon_gt_one ha]
  positivity

theorem charge_gap (ha : a^2+Q^2<1) : 0 < 1-Q^2 := by nlinarith [sq_nonneg a]

theorem horizon_formula (ha : a^2+Q^2<1) (m w : ℝ) :
    moment a m w (horizon a Q) = ((horizon a Q)^2+a^2)*(w-m*freq a Q) := by
  have hn := (area_pos ha).ne'
  unfold moment freq
  field_simp

theorem horizon_sign (ha : a^2+Q^2<1) (m w : ℝ) :
    moment a m w (horizon a Q) < 0 ↔ w < m*freq a Q := by
  rw [horizon_formula ha]
  conv_rhs => rw [← sub_neg]
  conv_lhs => rhs; rw [← mul_zero ((horizon a Q)^2+a^2)]
  exact mul_lt_mul_iff_right₀ (area_pos ha)

theorem horizon_sync (ha : a^2+Q^2<1) (m w : ℝ) :
    moment a m w (horizon a Q) = 0 ↔ w = m*freq a Q := by
  rw [horizon_formula ha,mul_eq_zero,sub_eq_zero]
  simp [(area_pos ha).ne']

theorem signed_super (ha : a^2+Q^2<1) (m w : ℝ) :
    w*moment a m w (horizon a Q) ≤ 0 ↔ w*(w-m*freq a Q) ≤ 0 := by
  rw [horizon_formula ha, mul_left_comm]
  conv_lhs => rhs; rw [← mul_zero ((horizon a Q)^2+a^2)]
  exact mul_le_mul_iff_right₀ (area_pos ha)

theorem charge_area_strict (ha : a^2+Q^2<1) :
    0 < (1-Q^2)*((horizon a Q)^2+a^2)-a^2 := by
  have ht := horizon_gt_one ha
  have h : 0 < (horizon a Q)^2+a^2-1 := by nlinarith [sq_nonneg a]
  nlinarith [mul_pos (charge_gap ha) h]

theorem angular_gap_identity (a m w Q R : ℝ) :
    a*w*((1-Q^2)*m-a*w) = -(1-Q^2)*(w*moment a m w R)
      + w^2*((1-Q^2)*(R^2+a^2)-a^2) := by unfold moment; ring

theorem angular_gap (ha : a^2+Q^2<1) (hw : w ≠ 0)
    (hs : w*(w-m*freq a Q) ≤ 0) : 0 < a*w*((1-Q^2)*m-a*w) := by
  rw [angular_gap_identity a m w Q (horizon a Q)]
  exact add_pos_of_nonneg_of_pos
    (mul_nonneg_of_nonpos_of_nonpos (neg_nonpos.mpr (charge_gap ha).le)
      ((signed_super ha m w).mpr hs))
    (mul_pos (sq_pos_of_ne_zero hw) (charge_area_strict ha))

theorem super_K_strict (ha : a^2+Q^2<1) (hq : Q ≠ 0) (hw : w ≠ 0)
    (hs : w*(w-m*freq a Q) ≤ 0) (l : ℝ) : l^2 < K Q l (a*w) m := by
  unfold K
  rw [mul_assoc (4*Q^2)]
  have he := angular_gap ha hw hs
  have hd := charge_gap ha
  exact lt_add_of_pos_right _ (div_pos (mul_pos (by positivity) he) (by positivity))

theorem super_K_pos (ha : a^2+Q^2<1) (hq : Q ≠ 0) (hw : w ≠ 0)
    (hs : w*(w-m*freq a Q) ≤ 0) (l : ℝ) : 0 < K Q l (a*w) m :=
  lt_of_le_of_lt (sq_nonneg l) (super_K_strict ha hq hw hs l)

theorem skew_split (hs : s^2=1-a^2-Q^2) (m w r : ℝ) :
    -(w*skew a Q m w r) =
    w^2*(r-1-s)*((r-1)^2+(r-1)*s+2*s) - (r-1)*(w*moment a m w (1+s)) := by
  unfold skew moment
  rw [delta_split hs]
  ring

theorem cubic_strict (hs : 0 ≤ s) (hr : 1+s < r) :
    0 < (r-1)^2+(r-1)*s+2*s := by
  have hx : 0 < r-1 := by linarith
  positivity

theorem no_stationary (hs : s^2=1-a^2-Q^2) (hs0 : 0 ≤ s) (hr : 1+s < r)
    (hw : w ≠ 0) (hsr : w*moment a m w (1+s) ≤ 0) : w*skew a Q m w r < 0 := by
  have h := mul_pos (mul_pos (sq_pos_of_ne_zero hw) (show 0 < r-1-s by linarith))
    (cubic_strict hs0 hr)
  have he := mul_nonpos_of_nonneg_of_nonpos (show 0 ≤ r-1 by linarith) hsr
  linarith only [skew_split hs m w r, h, he]

theorem no_stationary_physical (ha : a^2+Q^2<1) (hw : w ≠ 0)
    (hs : w*(w-m*freq a Q) ≤ 0) (hr : horizon a Q < r) : w*skew a Q m w r < 0 :=
  no_stationary (subext_sq ha) (subext_sqrt ha).le hr hw ((signed_super ha m w).mpr hs)

theorem skew_horizon (hs : s^2=1-a^2-Q^2) (m w : ℝ) :
    skew a Q m w (1+s) = s*moment a m w (1+s) := by
  unfold skew
  rw [delta_horizon hs]
  ring

theorem sharp_boundary (ha : a^2+Q^2<1) (m w : ℝ) :
    skew a Q m w (horizon a Q) = 0 ↔ w = m*freq a Q := by
  change skew a Q m w (1+Real.sqrt _) = 0 ↔ _
  rw [skew_horizon (subext_sq ha),mul_eq_zero]
  exact (or_iff_right (subext_sqrt ha).ne').trans (horizon_sync ha m w)

theorem derivative_moment (a m w r : ℝ) :
    HasDerivAt (moment a m w) (2*r*w) r := by
  convert (((hasDerivAt_id' r).pow 2).add_const (a^2) |>.const_mul w |>.sub_const (a*m)) using 1
  · rfl
  norm_num
  ring

theorem derivative_del (a Q r : ℝ) :
    HasDerivAt (del a Q) (2*(r-1)) r := by
  convert ((((hasDerivAt_id' r).pow 2).sub ((hasDerivAt_id' r).const_mul 2)).add_const (a^2)
    |>.add_const (Q^2)) using 1
  · rfl
  norm_num
  ring

theorem derivative_pot (a Q m w k r : ℝ) :
    HasDerivAt (pot a Q m w k) (slope a m w k r) r := by
  convert (((derivative_moment a m w r).pow 2).sub ((derivative_del a Q r).const_mul k)) using 1
  · rfl
  unfold slope
  norm_num
  ring

theorem double_identity (a Q m w k r : ℝ) :
    del a Q r*slope a m w k r - 2*(r-1)*pot a Q m w k r =
    -2*moment a m w r*skew a Q m w r := by
  unfold pot slope skew
  ring

theorem zero_moment_potential (hv : moment a m w r = 0) (Q k : ℝ) :
    pot a Q m w k r = -k*del a Q r := by unfold pot; rw [hv]; ring

theorem forbidden_at_zero (hv : moment a m w r = 0) (hd : 0 < del a Q r)
    (hk : 0 < k) : pot a Q m w k r < 0 := by
  rw [zero_moment_potential hv]
  exact mul_neg_of_neg_of_pos (by linarith) hd

theorem double_forces_skew (hd : 0 < del a Q r) (hk : 0 < k)
    (hp : pot a Q m w k r = 0) (hs : slope a m w k r = 0) : skew a Q m w r = 0 := by
  have hv : moment a m w r ≠ 0 := fun h => (forbidden_at_zero h hd hk).ne hp
  have eq := double_identity a Q m w k r
  rw [hs,hp] at eq
  apply (mul_eq_zero.mp (show -2*moment a m w r*skew a Q m w r = 0 by linarith)).resolve_left
  exact mul_ne_zero (by norm_num) hv

theorem no_double_root (ha : a^2+Q^2<1) (hq : Q ≠ 0) (hw : w ≠ 0)
    (hs : w*(w-m*freq a Q) ≤ 0) (hr : horizon a Q < r) (l : ℝ)
    (hp : pot a Q m w (K Q l (a*w) m) r = 0) :
    deriv (pot a Q m w (K Q l (a*w) m)) r ≠ 0 := by
  rw [(derivative_pot ..).deriv]
  intro bad
  have he := double_forces_skew (delta_positive (subext_sq ha) (subext_sqrt ha).le hr)
    (super_K_pos ha hq hw hs l) hp bad
  have hn := no_stationary_physical ha hw hs hr
  rw [he,mul_zero] at hn
  exact lt_irrefl _ hn

theorem sync_pot (ha : a^2+Q^2<1) (hs : w=m*freq a Q) (k : ℝ) :
    pot a Q m w k (horizon a Q) = 0 := by
  rw [zero_moment_potential ((horizon_sync ha m w).mpr hs)]
  unfold horizon
  rw [delta_horizon (subext_sq ha), mul_zero]

theorem sync_slope (ha : a^2+Q^2<1) (hs : w=m*freq a Q) (hk : 0 < k) :
    deriv (pot a Q m w k) (horizon a Q) < 0 := by
  rw [(derivative_pot ..).deriv]
  unfold slope
  rw [(horizon_sync ha m w).mpr hs, mul_zero, zero_sub]
  exact neg_neg_of_pos (mul_pos (mul_pos (by norm_num) (sub_pos.mpr (horizon_gt_one ha))) hk)

theorem exchange_radius (hw : w ≠ 0) (hs : w*moment a m w r < 0) :
    r^2 < a*m/w-a^2 := by
  apply lt_of_mul_lt_mul_left _ (sq_nonneg w)
  have h : w^2*(a*m/w-a^2)-w^2*r^2 = -(w*moment a m w r) := by
    unfold moment
    field_simp
    ring
  linarith

theorem exchange_exists (ha : a^2+Q^2<1) (hw : w ≠ 0)
    (hs : w*(w-m*freq a Q) < 0) :
    ∃ r, horizon a Q < r ∧ moment a m w r = 0 := by
  have hh : w*moment a m w (horizon a Q) < 0 := by
    rw [horizon_formula ha, mul_left_comm]
    exact mul_neg_of_pos_of_neg (area_pos ha) hs
  have h := exchange_radius hw hh
  have he := Real.sq_sqrt ((sq_nonneg _).trans h.le)
  refine ⟨Real.sqrt (a*m/w-a^2), ?_, ?_⟩
  · nlinarith [Real.sqrt_nonneg (a*m/w-a^2)]
  · unfold moment
    rw [he, sub_add_cancel]
    field_simp
    ring

theorem super_barrier (ha : a^2+Q^2<1) (hq : Q ≠ 0) (hw : w ≠ 0)
    (hs : w*(w-m*freq a Q) < 0) (l : ℝ) :
    ∃ r, horizon a Q < r ∧ pot a Q m w (K Q l (a*w) m) r < 0 := by
  obtain ⟨x,hx,hv⟩ := exchange_exists ha hw hs
  exact ⟨x,hx,forbidden_at_zero hv (delta_positive (subext_sq ha) (subext_sqrt ha).le hx)
    (super_K_pos ha hq hw hs.le l)⟩

theorem trap_difference (s x y : ℝ) (hx : 0 < x) (hy : x < y) :
    trap s y - trap s x = (y-x)*(x+y+2*s^2/(x*y)) := by
  have hy0 : 0 < y := hx.trans hy
  unfold trap
  field_simp
  ring

theorem trap_increasing (s x y : ℝ) (hx : 0 < x) (hy : x < y) :
    trap s x < trap s y := by
  have hy0 : 0 < y := hx.trans hy
  rw [← sub_pos, trap_difference s x y hx hy]
  exact mul_pos (sub_pos.mpr hy) (by positivity)

theorem stationary_parameter (hs : s^2=1-a^2-Q^2) (hw : w ≠ 0) (hr : 1 < r) :
    skew a Q m w r = 0 ↔ a^2-a*m/w = trap s (r-1) := by
  have hn := (sub_pos.mpr hr).ne'
  have he : skew a Q m w r = (r-1)*w*(a^2-a*m/w-trap s (r-1)) := by
    unfold skew moment trap
    rw [delta_split hs]
    field_simp
    ring
  rw [he, mul_eq_zero,or_iff_right (mul_ne_zero hn hw),sub_eq_zero]

theorem trap_unique (hs : s^2=1-a^2-Q^2) (hw : w ≠ 0) {x y : ℝ}
    (hx : 1 < x) (hy : x < y) (ex : skew a Q m w x = 0) (ey : skew a Q m w y = 0) :
    False := by
  have lt := trap_increasing s (x-1) (y-1) (by linarith) (by linarith)
  exact lt.ne (((stationary_parameter hs hw hx).mp ex).symm.trans
    ((stationary_parameter hs hw (hx.trans hy)).mp ey))

end
end KN
