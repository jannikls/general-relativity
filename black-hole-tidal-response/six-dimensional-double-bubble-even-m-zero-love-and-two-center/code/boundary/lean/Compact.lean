import Cls
open Cls
namespace Compact
noncomputable section

def A (d : ℝ) := 16*d^4+112*d^3+105*d^2+91*d-26
def B (d : ℝ) := 44*d^4+140*d^3-159*d^2+320*d-64
def sep (d p : ℝ) := p*(4+d)*(p+2*d+5)/(6*d)+2*(2*d^3+15*d^2+24*d+2)/(27*d)
def merge (u : ℝ) := 16/27+26*u/27-8*u^2

theorem product_cap (a : ℝ) : a*(1-a) ≤ 1/4 := by nlinarith [sq_nonneg (2*a-1)]
theorem masses_cap (a b : ℝ) (h : a+b=1) : a*b ≤ 1/4 := by
  rw [show b = 1-a by linarith]
  exact product_cap _
theorem physical_k (a b d p : ℝ) (ha : 0 ≤ a) (hb : 0 ≤ b) (hs : a+b=1)
    (hd : 0<d) (hp : 0<p) (hm : mr d p = a*b) : 0 < k2 d p :=
  k2_pos d p hd hp (hm.symm ▸ mul_nonneg ha hb) (hm.symm ▸ masses_cap a b hs)
theorem negative_requires_mass (d p : ℝ) (hd : 0<d) (hp : 0<p) (h : mr d p ≤ 1/4)
    (hn : k2 d p ≤ 0) : mr d p < 0 := by
  by_contra! h0
  exact (not_lt.mpr hn) (k2_pos d p hd hp h0 h)
theorem mr_clear (d p : ℝ) (hd : d ≠ 0) :
    9*d*mr d p = (4+d)*p*(3*p+2*d-1) := by unfold mr; field_simp
theorem mass_discriminant (d p : ℝ) (hd : d ≠ 0) :
    (4+d)*((6*p+2*d-1)^2-(1-2*d)^2) = 108*d*mr d p := by
  unfold mr; field_simp; ring
theorem root_reflection (d p : ℝ) : mr d ((1-2*d)/3-p) = mr d p := by
  unfold mr; ring
theorem mr_massless (d : ℝ) : mr d ((1-2*d)/3) = 0 := by unfold mr; ring
theorem negative_range (d p : ℝ) (hd : 0<d) (hp : 0<p) (hm : mr d p < 0) :
    p < (1-2*d)/3 ∧ d < 1/2 := by
  have t : 3*p+2*d-1 < 0 := by
    by_contra! ht
    have : 0 ≤ mr d p := by unfold mr; positivity
    linarith
  constructor <;> linarith
theorem k_sign (d p : ℝ) (hd : 0<d) (hp : 0<p) : k2 d p < 0 ↔ F d p < 0 := by
  unfold k2
  constructor
  · intro hn
    by_contra! h
    have : 0 ≤ d*(4+d)*p*F d p/486 := by positivity
    linarith
  · intro hn
    exact div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg (by positivity) hn) (by norm_num)
theorem pull_apart (d p : ℝ) (hd : 0<d) (hp : 0<p) : 0<sep d p := by unfold sep; positivity
theorem exact_witness : (1:ℝ)/10 < 21784/100000 ∧ mr (1/10) (1/10) = -41/180 ∧ k2 (1/10) (1/10)<0 := by
  unfold mr k2 F; norm_num
theorem negative_not_sufficient : mr (1/10) (13/50)<0 ∧ 0<k2 (1/10) (13/50) := by
  unfold mr k2 F; norm_num
theorem unphysical_root_warning : F (1/4) 1 < 0 ∧ 1/4 < mr (1/4) 1 ∧ 0 < F (1/4) 0 := by
  unfold mr F; norm_num
theorem compact_shift (d s : ℝ) : F d ((1-2*d)/3+s) =
    54*d^2*(4+d)+6*d*(26+69*d+60*d^2+8*d^3)*s-27*(16-7*d)*(4+d)*s^2*((1-2*d)/3+s) := by unfold F; ring
theorem cubic_split (d p : ℝ) : F d p = 27*(7*d-16)*(4+d)*p^2*(p-2/3*(1-2*d))+3*B d*p+2*d*A d := by rfl
theorem constant_sign (d : ℝ) : F d 0 = 2*d*A d := by unfold F A; ring
theorem small_A : A (21784/100000)<0 := by unfold A; norm_num
theorem upper_A : 0 < A (217841/1000000) := by unfold A; norm_num
theorem threshold_B : B (218/1000)<0 := by unfold B; norm_num
theorem massless_positive (d : ℝ) (h : 0<d) (h' : d<1/2) : 0 < k2 d ((1-2*d)/3) := by
  rw [k2_massless]
  have : 0<1-2*d := by linarith
  positivity
theorem merge_equal : merge (1/4) = 1/3 := by unfold merge; norm_num
theorem merge_light : merge 0 = 16/27 := by unfold merge; norm_num
theorem merge_split (u : ℝ) : merge u - 1/3 = (1-4*u)*(7/27+2*u) := by unfold merge; ring
theorem merge_min (u : ℝ) (ha : 0≤u) (hb : u≤1/4) : 1/3 ≤ merge u := by
  apply sub_nonneg.mp
  rw [merge_split]
  exact mul_nonneg (by linarith) (by linarith)
theorem leading_cancel (u : ℝ) :
    (4:ℝ)/3*(216 + 156*(9*u/4) - 576*(9*u/4)^2)/486 = merge u := by unfold merge; ring
theorem wide_coefficient (u : ℝ) : (9*u/2)*32/486 = 8*u/27 := by ring
theorem wide_equal : (8:ℝ)/27*(1/4)=2/27 := by norm_num
theorem mu_bound (u : ℝ) (_h : 0≤u) : u ≤ u*(1+u) := by nlinarith [sq_nonneg u]
theorem negative_mass_bound (d p u : ℝ) (hd : 0<d) (hp : 0<p) (hu : 0≤u)
    (hm : mr d p = -u*(1+u)) : u ≤ p*(4+d)/(9*d) := by
  have h := mr_clear d p hd.ne'
  rw [hm] at h
  rw [le_div_iff₀ (by positivity)]
  nlinarith [mul_le_mul_of_nonneg_left (mu_bound u hu) hd.le,
    show 0 ≤ (4+d)*p*(3*p+2*d) by positivity]
theorem regular_margin (d p u : ℝ) (hd : 0<d) (hp : 0<p) (h : u ≤ p*(4+d)/(9*d)) :
    4*(u/d) < 4*p*(4+d)/d^2 := by
  rw [le_div_iff₀ (by positivity)] at h
  field_simp
  nlinarith [mul_pos hp hd]
theorem centre_lower (x y m u : ℝ) (hx : 1≤x) (hy : -1≤y) (hm : 0<m) (hu : 0≤u) :
    -2*u ≤ m*x+(m+2*u)*y := by
  nlinarith [mul_nonneg (show 0≤m+2*u by linarith) (show 0≤y+1 by linarith)]
theorem no_ctc_slack (x y : ℝ) (hx : 1≤x) (hy : y^2≤1) :
    0 ≤ 8*(x^2-1)+(1-y^2)*(3*x+5) := by
  nlinarith [mul_nonneg (sub_nonneg.mpr hy) (show 0≤3*x+5 by linarith)]
theorem omega_identity (x y : ℝ) :
    x^2+y^2-2-(x^2-y^2)-(x*y-1)*(x+y)+(x*y+1)*(x-y)=2*(x-1)*(1-y^2) := by ring
theorem family_mass (t : ℝ) (h : t ≠ 0) :
    1- (-(3*t^2-9*t+4)/(18*t)) = (3*t^2+9*t+4)/(18*t) := by field_simp; ring
theorem family_p (t : ℝ) (h : 1<t) : 0 < (t^2-1)/(2*(3*t^2-1)) := by
  have : 0 < t^2-1 := by nlinarith
  exact div_pos this (by nlinarith)
theorem family_two : 0 < k2 (13/27) (3/22) := by unfold k2 F; norm_num
theorem family_five : k2 (38/675) (6/37)<0 := by unfold k2 F; norm_num
end
end Compact
#print axioms Compact.product_cap
#print axioms Compact.masses_cap
#print axioms Compact.physical_k
#print axioms Compact.negative_requires_mass
#print axioms Compact.mr_clear
#print axioms Compact.mass_discriminant
#print axioms Compact.root_reflection
#print axioms Compact.mr_massless
#print axioms Compact.negative_range
#print axioms Compact.k_sign
#print axioms Compact.pull_apart
#print axioms Compact.exact_witness
#print axioms Compact.negative_not_sufficient
#print axioms Compact.unphysical_root_warning
#print axioms Compact.compact_shift
#print axioms Compact.cubic_split
#print axioms Compact.constant_sign
#print axioms Compact.small_A
#print axioms Compact.upper_A
#print axioms Compact.threshold_B
#print axioms Compact.massless_positive
#print axioms Compact.merge_equal
#print axioms Compact.merge_light
#print axioms Compact.merge_split
#print axioms Compact.merge_min
#print axioms Compact.leading_cancel
#print axioms Compact.wide_coefficient
#print axioms Compact.wide_equal
#print axioms Compact.mu_bound
#print axioms Compact.negative_mass_bound
#print axioms Compact.regular_margin
#print axioms Compact.centre_lower
#print axioms Compact.no_ctc_slack
#print axioms Compact.omega_identity
#print axioms Compact.family_mass
#print axioms Compact.family_p
#print axioms Compact.family_two
#print axioms Compact.family_five
