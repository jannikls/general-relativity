import Weights
namespace KN
noncomputable section
set_option maxHeartbeats 1500000

def area (a r : ℝ) := r^2+a^2
def normPot (a Q m w k r : ℝ) := pot a Q m w k r / (w^2*area a r^2)
def slopeNum (a Q m w k r : ℝ) :=
  area a r * slope a m w k r - 4*r*pot a Q m w k r
variable {a Q m w k r : ℝ}

theorem derivative_area (a r : ℝ) : HasDerivAt (area a) (2*r) r := by
  convert ((hasDerivAt_id' r).pow 2).add_const (a^2) using 1
  · rfl
  norm_num

theorem derivative_normPot (hw : w ≠ 0) (hr : 0 < r) (a Q m k : ℝ) :
    HasDerivAt (normPot a Q m w k) (slopeNum a Q m w k r/(w^2*area a r^3)) r := by
  have ha : 0 < area a r := by unfold area; positivity
  convert (derivative_pot a Q m w k r).div (((derivative_area a r).pow 2).const_mul (w^2))
     (show w^2 * area a r^2 ≠ 0 by positivity) using 1
  · rfl
  unfold slopeNum
  norm_num
  field_simp
  ring

theorem allowed_slope_identity (a Q m w k r : ℝ) :
    w*moment a m w r*slopeNum a Q m w k r =
    4*r*(w*(a*m))*pot a Q m w k r - 2*k*area a r*(w*skew a Q m w r) := by
  unfold slopeNum slope area pot skew moment
  ring

theorem corotating (ha : a^2+Q^2<1) (hw : w ≠ 0) (hs : w*(w-m*freq a Q) ≤ 0) :
    0 < w*(a*m) := by
  have he := (signed_super ha m w).mpr hs
  unfold moment at he
  nlinarith only [he,mul_pos (sq_pos_of_ne_zero hw) (area_pos ha)]

theorem normPot_allowed_slope (ha : a^2+Q^2<1) (hw : w ≠ 0)
    (hs : w*(w-m*freq a Q) ≤ 0) (hr : horizon a Q < r)
    (hk : 0 < k) (hp : 0 ≤ pot a Q m w k r) :
    0 < w*moment a m w r * deriv (normPot a Q m w k) r := by
  have hn := no_stationary_physical ha hw hs hr
  have hh : 0 < r := by linarith [horizon_gt_one ha]
  have har : 0 < area a r := by unfold area; positivity
  rw [(derivative_normPot hw hh a Q m k).deriv, ← mul_div_assoc, allowed_slope_identity]
  apply div_pos _ (by positivity)
  have hc := corotating ha hw hs
  exact sub_pos.mpr (lt_of_lt_of_le (mul_neg_of_pos_of_neg (by positivity) hn) (by positivity))

theorem inner_allowed (ha : a^2+Q^2<1) (hw : w ≠ 0)
    (hs : w*(w-m*freq a Q) ≤ 0) (hr : horizon a Q < r)
    (hk : 0 < k) (hp : 0 ≤ pot a Q m w k r) (hi : w*moment a m w r < 0) :
    deriv (normPot a Q m w k) r < 0 := by
  by_contra! h
  exact (normPot_allowed_slope ha hw hs hr hk hp).not_ge (mul_nonpos_of_nonpos_of_nonneg hi.le h)

theorem outer_allowed (ha : a^2+Q^2<1) (hw : w ≠ 0)
    (hs : w*(w-m*freq a Q) ≤ 0) (hr : horizon a Q < r)
    (hk : 0 < k) (hp : 0 ≤ pot a Q m w k r) (ho : 0 < w*moment a m w r) :
    0 < deriv (normPot a Q m w k) r :=
  pos_of_mul_pos_right (normPot_allowed_slope ha hw hs hr hk hp) ho.le

theorem no_barrier_nonpos (hk : k ≤ 0) (hd : 0 < del a Q r) (m w : ℝ) :
    0 ≤ pot a Q m w k r := by
  unfold pot
  exact sub_nonneg.mpr ((mul_nonpos_of_nonpos_of_nonneg hk hd.le).trans (sq_nonneg _))

theorem barrier_iff (ha : a^2+Q^2<1) (hw : w ≠ 0) (hs : w*(w-m*freq a Q) < 0) (k : ℝ) :
    (∃ x, horizon a Q < x ∧ pot a Q m w k x < 0) ↔ 0 < k := by
  constructor
  · rintro ⟨x,hx,hp⟩
    by_contra! h
    exact hp.not_ge (no_barrier_nonpos h (delta_positive (subext_sq ha) (subext_sqrt ha).le hx) m w)
  · intro hk
    obtain ⟨x,hx,hv⟩ := exchange_exists ha hw hs
    exact ⟨x,hx,forbidden_at_zero hv (delta_positive (subext_sq ha) (subext_sqrt ha).le hx) hk⟩

theorem critical_obstruction (hw : w ≠ 0) (hr : 0 < r) (hv : moment a m w r = 0)
    (Q g p q h : ℝ) : ¬ Bulk (normPot a Q m w 0 r) (g*deriv (normPot a Q m w 0) r) p q h := by
  rw [(derivative_normPot hw hr a Q m 0).deriv]
  simp only [slopeNum,normPot,slope,pot,hv,zero_pow (by decide : (2:ℕ) ≠ 0),mul_zero,zero_mul,
    sub_zero,zero_div]
  exact tangent_fails p q h

theorem nonzero_at_turn (hk : 0 < k) (hd : 0 < del a Q r) (hp : pot a Q m w k r = 0) :
    moment a m w r ≠ 0 :=
  fun h => (forbidden_at_zero h hd hk).ne hp

theorem signed_moment_increasing (a m : ℝ) (hw : w ≠ 0) {x y : ℝ}
    (hx : 0 < x) (hxy : x < y) : w*moment a m w x < w*moment a m w y := by
  unfold moment
  have h : x^2 < y^2 := by nlinarith
  nlinarith only [mul_lt_mul_of_pos_left h (sq_pos_of_ne_zero hw)]

theorem trapped_ratio_derivative (hd : 0 < del a Q r) (m w : ℝ) :
    HasDerivAt (fun x => (moment a m w x)^2/del a Q x)
      (-2*moment a m w r*skew a Q m w r/(del a Q r)^2) r := by
  convert ((derivative_moment a m w r).pow 2).div (derivative_del a Q r) hd.ne' using 1
  unfold skew
  norm_num
  ring
end
end KN
