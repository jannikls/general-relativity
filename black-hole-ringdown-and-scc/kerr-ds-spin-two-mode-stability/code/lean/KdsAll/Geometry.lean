import Mathlib

/-!
Root geometry for §§2,4. The event root is one. All quantities are
real, with nonnegative orientation of the spin. The strict window
excludes the static edge, where both thresholds are zero.
-/
noncomputable section
namespace KdsAll.Geometry
open Filter Topology

structure Triangle (x c : ℝ) : Prop where
  x0 : 0 ≤ x
  x1 : x < 1
  c1 : 1 < c

def d (x c : ℝ) := 1 + x + c
def D₀ (x c : ℝ) := 1 + x + x^2 + c*(1+x) + c^2
def W (x c : ℝ) := (D₀ x c + Real.sqrt (D₀ x c ^ 2 + 4*x*c*d x c))/2
def h (x c : ℝ) := x*c*d x c / W x c
def a (x c : ℝ) := Real.sqrt (h x c)
def α (x c : ℝ) := h x c / W x c
def X (x c : ℝ) := 1 + α x c
def M (x c : ℝ) := (1+x)*(x+c)*(1+c)/(2*W x c)
def Λ (x c : ℝ) := 3/W x c
def D (x c r : ℝ) := -(r+d x c)*(r-x)*(r-1)*(r-c)/W x c

def N (x c : ℝ) := (c+d x c)*(1-x)
def n (x c : ℝ) := W x c/N x c
def δ (x c : ℝ) := (x+d x c)*(c-1)/N x c
def Z (x c : ℝ) := 1+δ x c

variable {x c : ℝ}
namespace Triangle
variable (t : Triangle x c)

include t

theorem c0 : 0 < c := lt_trans zero_lt_one t.c1

theorem d_pos : 0 < d x c := by unfold d; linarith [t.x0, t.c0]

theorem D₀_pos : 0 < D₀ x c := by
  have := t.c0
  have := t.x0
  unfold D₀
  positivity

theorem W_pos : 0 < W x c := by
  have := t.D₀_pos
  unfold W
  positivity

theorem h_nn : 0 ≤ h x c := by
  have := t.x0
  have := t.c0
  have := t.d_pos
  have := t.W_pos
  unfold h
  positivity

theorem hW : h x c * W x c = x*c*d x c := div_mul_cancel₀ _ t.W_pos.ne'

theorem a_sq : a x c ^ 2 = h x c := Real.sq_sqrt t.h_nn

theorem a_pos (hx : 0 < x) : 0 < a x c := by
  have := t.c0
  have := t.d_pos
  have := t.W_pos
  unfold a h
  positivity

theorem α_nn : 0 ≤ α x c := div_nonneg t.h_nn t.W_pos.le

theorem X_pos : 0 < X x c := add_pos_of_pos_of_nonneg zero_lt_one t.α_nn

theorem W_eq : W x c = D₀ x c + h x c := by
  have := t.x0
  have := t.c0
  have := t.d_pos
  have disc : 0 ≤ D₀ x c ^ 2 + 4*x*c*d x c := by positivity
  apply mul_right_cancel₀ t.W_pos.ne'
  rw [add_mul, t.hW]
  unfold W
  linarith only [Real.sq_sqrt disc]

theorem D_eq (r : ℝ) :
    D x c r = (r^2 + h x c)*(1-r^2/W x c) - 2*M x c*r := by
  have := t.W_pos
  unfold D M
  field_simp
  have h1 := t.W_eq
  have h2 := t.hW
  unfold D₀ d at *
  linear_combination -r^2*h1 - h2

theorem N_pos : 0 < N x c :=
  mul_pos (add_pos t.c0 t.d_pos) (sub_pos.mpr t.x1)

theorem n_pos : 0 < n x c := div_pos t.W_pos t.N_pos

theorem δ_pos : 0 < δ x c :=
  div_pos (mul_pos (add_pos_of_nonneg_of_pos t.x0 t.d_pos) (sub_pos.mpr t.c1)) t.N_pos

theorem Z_gt : 1 < Z x c := by unfold Z; linarith [t.δ_pos]

theorem Z_eq : Z x c = (1+d x c)*(c-x)/N x c := by
  have := t.N_pos
  unfold Z δ
  field_simp
  unfold N d
  ring

/-- Two strict polynomial comparisons, before solving the quadratic for α. -/
theorem root_ratio : 12 * (x*c*d x c) < D₀ x c ^ 2 := by
  have hs : 2*d x c ^ 2 ≤ 3*D₀ x c := by
    unfold D₀ d
    linarith only [sq_nonneg (1-x), sq_nonneg (1-c), sq_nonneg (x-c)]
  have hp : 27*(x*c) < d x c ^ 3 := by
    have hu : 0 < 1-x := sub_pos.mpr t.x1
    have hv : 0 < c + 4*(1+x) := by linarith [t.x0, t.c0]
    unfold d
    linarith only [mul_nonneg (sq_nonneg (2*c-1-x)) hv.le,
      mul_pos (sq_pos_of_pos hu) t.c0]
  have hsq := pow_le_pow_left₀ (by positivity) hs 2
  linarith only [hsq, mul_lt_mul_of_pos_right hp t.d_pos]

theorem α_lt : α x c < 7-4*Real.sqrt 3 := by
  have ha : α x c * W x c = h x c := div_mul_cancel₀ _ t.W_pos.ne'
  have hu : α x c < 1 := by
    apply (div_lt_iff₀ t.W_pos).mpr
    linarith only [t.W_eq, t.D₀_pos]
  have hq : 12*α x c < (1-α x c)^2 := by
    apply lt_of_mul_lt_mul_right _ (sq_nonneg (W x c))
    rw [← mul_pow, sub_mul, ha, one_mul, show W x c - h x c = D₀ x c by linarith [t.W_eq]]
    rw [show 12*α x c * W x c ^ 2 = 12*(x*c*d x c) by
      rw [← t.hW, ← ha]; ring]
    exact t.root_ratio
  have hlt : 4*Real.sqrt 3 < 7-α x c := by
    apply lt_of_pow_lt_pow_left₀ 2 (by linarith only [hu])
    linarith only [hq, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)]
  linarith only [hlt]

end Triangle

theorem sharp_lt_eight_percent : 7-4*Real.sqrt 3 < 2/25 := by
  nlinarith [Real.sqrt_nonneg 3, Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)]

theorem α_apex : α 1 1 = 7-4*Real.sqrt 3 := by
  have h3 := Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)
  have he : Real.sqrt 48 = 4*Real.sqrt 3 := by
    rw [show (48:ℝ) = 4^2*3 by norm_num, Real.sqrt_mul (by norm_num),
      Real.sqrt_sq (by norm_num)]
  norm_num [α, h, W, D₀, d, he]
  field_simp
  nlinarith

theorem α_limit : Tendsto (fun u : ℝ => α (1-u) (1+u)) (𝓝[>] 0)
    (𝓝 (7-4*Real.sqrt 3)) := by
  have hc : ContinuousAt (fun u : ℝ => α (1-u) (1+u)) 0 := by
    unfold α h W D₀ d
    fun_prop (disch := norm_num <;> positivity)
  have hl := hc.continuousWithinAt (s := Set.Ioi 0)
  simpa [ContinuousWithinAt, α_apex] using hl

theorem α_supremum :
    IsLUB {b | ∃ x c, Triangle x c ∧ b = α x c} (7-4*Real.sqrt 3) := by
  constructor
  · rintro b ⟨x,c,t,rfl⟩
    exact t.α_lt.le
  · intro b hb
    apply le_of_tendsto α_limit
    filter_upwards [self_mem_nhdsWithin, mem_nhdsWithin_of_mem_nhds
      (gt_mem_nhds (show (0:ℝ) < 1 by norm_num))] with u hu hv
    change 0 < u at hu
    change u < 1 at hv
    exact hb ⟨1-u, 1+u, ⟨by linarith, by linarith, by linarith⟩, rfl⟩


/-- Product-rule derivative, also used to define residues. -/
def D' (x c r : ℝ) :=
  (-1*(r-x)*(r-1)*(r-c) - (r+d x c)*(r-1)*(r-c)
   - (r+d x c)*(r-x)*(r-c) - (r+d x c)*(r-x)*(r-1))/W x c

theorem D_derivative (x c r : ℝ) : HasDerivAt (D x c) (D' x c r) r := by
  convert (((((hasDerivAt_id' r).add_const (d x c)).neg.mul
    ((hasDerivAt_id' r).sub_const x)).mul
    ((hasDerivAt_id' r).sub_const 1)).mul
    ((hasDerivAt_id' r).sub_const c)).div_const (W x c) using 1
  · rfl
  · simp only [D', Pi.mul_apply, Pi.neg_apply]
    ring

def res (x c r ω κ : ℝ) := ((r^2+h x c)*ω-κ)/D' x c r
def ξ (x c r ω p : ℝ) := res x c r ω (a x c*X x c*p)

theorem D'_x (x c : ℝ) : D' x c x = -((x+d x c)*(1-x)*(c-x))/W x c := by
  unfold D'
  ring

theorem D'_one (x c : ℝ) : D' x c 1 = ((1+d x c)*(1-x)*(c-1))/W x c := by
  unfold D'
  ring

theorem D'_c (x c : ℝ) : D' x c c = -((c+d x c)*(c-x)*(c-1))/W x c := by
  unfold D'
  ring

theorem D'_neg (x c : ℝ) :
    D' x c (-d x c) = (x+d x c)*(1+d x c)*(c+d x c)/W x c := by
  unfold D'
  ring

def DMinus (x c : ℝ) := c*d x c-x+2*h x c
def DPlus (x c : ℝ) := d x c-x*c+2*h x c
def βMinus (x c : ℝ) := 2*a x c*X x c/DMinus x c
def βPlus (x c : ℝ) := 2*a x c*X x c/DPlus x c
def dMinus (x c : ℝ) := res x c 1 1 0 + res x c x 1 0
def dPlus (x c : ℝ) := -res x c c 1 0 - res x c x 1 0

def A (x c ω p : ℝ) := ξ x c 1 ω p + ξ x c x ω p
def B (x c ω p : ℝ) := -ξ x c c ω p - ξ x c x ω p
def Q (x c ω p : ℝ) := Z x c * A x c ω p - B x c ω p
def o (x c ω p : ℝ) := Z x c * (A x c ω p-B x c ω p)/Q x c ω p
def U (x c ω p : ℝ) := 4*Z x c * ξ x c x ω p * ξ x c (-d x c) ω p

theorem static (c : ℝ) : a 0 c = 0 ∧ βMinus 0 c = 0 ∧ βPlus 0 c = 0 := by
  simp [a,h,βMinus,βPlus]

namespace Triangle
variable (t : Triangle x c)
include t

theorem DPlus_lower : 2*(1+h x c) < DPlus x c := by
  unfold DPlus d
  linarith only [mul_pos (sub_pos.mpr t.c1) (sub_pos.mpr t.x1)]

theorem DPlus_pos : 0 < DPlus x c := by linarith only [t.DPlus_lower, t.h_nn]

theorem DMinus_gt : DPlus x c < DMinus x c := by
  unfold DPlus DMinus
  have he : c*d x c-x-(d x c-x*c) = (c-1)*(d x c+x) := by unfold d; ring
  linarith only [he, mul_pos (sub_pos.mpr t.c1) (add_pos_of_pos_of_nonneg t.d_pos t.x0)]

theorem DMinus_pos : 0 < DMinus x c := lt_trans t.DPlus_pos t.DMinus_gt

theorem β_order (hx : 0 < x) : 0 < βMinus x c ∧ βMinus x c < βPlus x c := by
  have hn := mul_pos (mul_pos (show (0:ℝ) < 2 by norm_num) (t.a_pos hx)) t.X_pos
  exact ⟨div_pos hn t.DMinus_pos, div_lt_div_of_pos_left hn t.DPlus_pos t.DMinus_gt⟩

theorem h_shift : x*W x c - h x c * W x c = x*(1+x+x^2+h x c) := by
  rw [t.hW, t.W_eq]
  unfold D₀ d
  ring

theorem h_le : h x c ≤ x := by
  have := t.x0
  have := t.h_nn
  apply le_of_mul_le_mul_right _ t.W_pos
  linarith only [t.h_shift, show 0 ≤ x*(1+x+x^2+h x c) by positivity]

theorem h_angular : h x c * (1+2*α x c) ≤ x := by
  have ha : α x c * W x c = h x c := div_mul_cancel₀ _ t.W_pos.ne'
  have hu : 2*h x c ^ 2 ≤ x*(1+x+x^2+h x c) := by
    have := t.x0
    have := t.h_nn
    nlinarith only [pow_le_pow_left₀ t.h_nn t.h_le 2, mul_nonneg t.x0 (sub_pos.mpr t.x1).le,
      show 0 ≤ x*(x^2+h x c) by positivity]
  apply le_of_mul_le_mul_right _ t.W_pos
  rw [mul_assoc, add_mul, one_mul, mul_assoc (2:ℝ), ha]
  linarith only [hu, t.h_shift]

theorem DMinus_le : DMinus x c ≤ W x c := by
  rw [t.W_eq]
  unfold DMinus d D₀
  linarith only [t.h_le, sq_nonneg x, t.x0]

theorem β_caps (hx : 0 < x) :
    a x c*X x c/(d x c ^ 2+h x c) < βMinus x c ∧
    βPlus x c < a x c*X x c/(1+h x c) := by
  have := t.h_nn
  have := t.d_pos
  have hn := mul_pos (t.a_pos hx) t.X_pos
  have h2 : DMinus x c < 2*(d x c ^ 2+h x c) := by
    have h3 : 0 < 2*d x c-c := by unfold d; linarith only [t.c0,hx]
    unfold DMinus
    linarith only [hx, mul_pos t.d_pos h3]
  constructor
  · apply (div_lt_div_iff₀ (by positivity) t.DMinus_pos).mpr
    linarith only [mul_lt_mul_of_pos_left h2 hn]
  · apply (div_lt_div_iff₀ t.DPlus_pos (by positivity)).mpr
    linarith only [mul_lt_mul_of_pos_left t.DPlus_lower hn]

/-- §4, bounds on the dimensionless physical frequency r = aω/m. -/
theorem angular_window (hx : 0 < x) {r : ℝ}
    (hl : βMinus x c < r) (hr : r < βPlus x c) :
    2*α x c ≤ 2*h x c*X x c / DMinus x c ∧
    2*h x c*X x c / DMinus x c < a x c*r ∧
    a x c*r < h x c * X x c/(1+h x c) ∧ h x c * X x c/(1+h x c) < 1/2 := by
  refine ⟨?_, ?_, ?_, ?_⟩
  · have hX : 1 ≤ X x c := by unfold X; linarith [t.α_nn]
    unfold α
    rw [← mul_div_assoc]
    apply (div_le_div_iff₀ t.W_pos t.DMinus_pos).mpr
    have he := mul_le_mul_of_nonneg_left hX t.W_pos.le
    linarith only [mul_le_mul_of_nonneg_left
      (show DMinus x c ≤ W x c * X x c by linarith [t.DMinus_le]) t.h_nn]
  · convert mul_lt_mul_of_pos_left hl (t.a_pos hx) using 1
    unfold βMinus
    rw [← t.a_sq]
    ring
  · convert mul_lt_mul_of_pos_left (lt_trans hr (t.β_caps hx).2) (t.a_pos hx) using 1
    rw [← t.a_sq]
    ring
  · have := t.h_nn
    apply (div_lt_div_iff₀ (by positivity) (by norm_num)).mpr
    unfold X
    linarith only [t.x1, t.h_angular]

theorem res_A (ω κ : ℝ) :
    res x c 1 ω κ + res x c x ω κ =
      W x c*(1+x)*(DMinus x c*ω-2*κ)/((1+d x c)*(x+d x c)*(c-1)*(c-x)) := by
  have := t.W_pos
  have := t.x0
  have := t.d_pos
  have := sub_pos.mpr t.x1
  have := sub_pos.mpr t.c1
  have := sub_pos.mpr (lt_trans t.x1 t.c1)
  unfold res
  rw [D'_one, D'_x]
  field_simp
  unfold DMinus d
  ring

theorem res_B (ω κ : ℝ) :
    -res x c c ω κ - res x c x ω κ =
      W x c*(c+x)*(DPlus x c*ω-2*κ)/((c+d x c)*(x+d x c)*(c-1)*(1-x)) := by
  have := t.W_pos
  have := t.x0
  have := t.c0
  have := t.d_pos
  have := sub_pos.mpr t.x1
  have := sub_pos.mpr t.c1
  have := sub_pos.mpr (lt_trans t.x1 t.c1)
  unfold res
  rw [D'_c, D'_x]
  field_simp
  unfold DPlus d
  ring

theorem dMinus_pos : 0 < dMinus x c := by
  have := t.W_pos
  have := t.x0
  have := t.d_pos
  have := sub_pos.mpr t.c1
  have := sub_pos.mpr (lt_trans t.x1 t.c1)
  have := t.DMinus_pos
  simp only [dMinus, t.res_A, mul_one, mul_zero, sub_zero]
  positivity

theorem dPlus_pos : 0 < dPlus x c := by
  have := t.W_pos
  have := t.x0
  have := t.c0
  have := t.d_pos
  have := sub_pos.mpr t.x1
  have := sub_pos.mpr t.c1
  have := t.DPlus_pos
  simp only [dPlus, t.res_B, mul_one, mul_zero, sub_zero]
  positivity

theorem exchanged_A (ω p : ℝ) : A x c ω p = dMinus x c*(ω-p*βMinus x c) := by
  have := t.DMinus_pos
  unfold A ξ dMinus βMinus
  rw [t.res_A, t.res_A, div_mul_eq_mul_div]
  congr 1
  field_simp
  ring

theorem exchanged_B (ω p : ℝ) : B x c ω p = dPlus x c*(ω-p*βPlus x c) := by
  have := t.DPlus_pos
  unfold B ξ dPlus βPlus
  rw [t.res_B, t.res_B, div_mul_eq_mul_div]
  congr 1
  field_simp
  ring

theorem residue_sum (ω p : ℝ) :
    ξ x c 1 ω p + ξ x c c ω p + ξ x c x ω p + ξ x c (-d x c) ω p = 0 := by
  have := t.W_pos
  have := t.x0
  have := t.c0
  have := t.d_pos
  have := sub_pos.mpr t.x1
  have := sub_pos.mpr t.c1
  have := sub_pos.mpr (lt_trans t.x1 t.c1)
  unfold ξ res
  rw [D'_one, D'_x, D'_c, D'_neg]
  field_simp
  ring


theorem g_identity (ω p : ℝ) :
    (ξ x c x ω p + ξ x c (-d x c) ω p)^2 - (A x c ω p - B x c ω p)^2 =
    4 * ξ x c x ω p * ξ x c (-d x c) ω p := by
  have he : A x c ω p - B x c ω p = ξ x c x ω p - ξ x c (-d x c) ω p := by
    unfold A B
    linarith only [t.residue_sum ω p]
  rw [he]
  ring

end Triangle

/-- The nonzero-amplitude flux alternative, before using any angular estimate. -/
theorem flux_interval {l r ω u v : ℝ} (hu : 0 < u) (hv : 0 < v) (hlr : l ≤ r)
    (he : u*(ω-l) + v*(ω-r) = 0) : (l < ω ∧ ω < r) ∨ (l = ω ∧ ω = r) := by
  rcases hlr.eq_or_lt with h | h
  · rw [h, ← add_mul] at he
    have := (mul_eq_zero.mp he).resolve_left (add_pos hu hv).ne'
    right
    constructor <;> linarith
  · left
    constructor
    · by_contra! h'
      linarith only [he, mul_nonpos_of_nonneg_of_nonpos hu.le (sub_nonpos.mpr h'),
        mul_neg_of_pos_of_neg hv (sub_neg.mpr (lt_of_le_of_lt h' h))]
    · by_contra! h'
      linarith only [he, mul_pos hu (sub_pos.mpr (lt_of_lt_of_le h h')),
        mul_nonneg hv.le (sub_nonneg.mpr h')]

structure Window (x c ω p : ℝ) : Prop extends Triangle x c where
  rotating : 0 < x
  prograde : 0 < p
  lower : p*βMinus x c < ω
  upper : ω < p*βPlus x c

variable {ω p : ℝ}

theorem Triangle.flux (t : Triangle x c) (hp : 0 ≤ p) {L R : ℝ} (hl : 0 < L) (hr : 0 < R)
    (he : -(δ x c*B x c ω p)*L = δ x c*Z x c*A x c ω p*R) :
    Window x c ω p ∨ (ω = 0 ∧ a x c*p = 0 ∧ A x c ω p = 0 ∧ B x c ω p = 0) := by
  have hz : 0 < Z x c := lt_trans zero_lt_one t.Z_gt
  rw [t.exchanged_A, t.exchanged_B] at he
  have hb : βMinus x c ≤ βPlus x c := by
    rcases t.x0.eq_or_lt with h | h
    · rw [← h, (static c).2.1, (static c).2.2]
    · exact (t.β_order h).2.le
  have hi := flux_interval (ω := ω)
    (mul_pos (mul_pos (mul_pos t.δ_pos hz) t.dMinus_pos) hr)
    (mul_pos (mul_pos t.δ_pos t.dPlus_pos) hl)
    (mul_le_mul_of_nonneg_left hb hp) (by linarith only [he])
  rcases hi with ⟨hlow,hhigh⟩ | ⟨hlow,hhigh⟩
  · left
    refine ⟨t, ?_, ?_, hlow, hhigh⟩
    · rcases t.x0.eq_or_lt with h | h
      · rw [← h, (static c).2.1] at hlow
        rw [← h, (static c).2.2] at hhigh
        linarith
      · exact h
    · rcases hp.eq_or_lt with h | h
      · rw [← h, zero_mul] at hlow hhigh
        linarith
      · exact h
  · right
    rw [t.exchanged_A, t.exchanged_B, hlow, ← hhigh, sub_self, mul_zero, mul_zero]
    refine ⟨?_, ?_, rfl, rfl⟩
    · rcases t.x0.eq_or_lt with h | h
      · rw [← h, (static c).2.1, mul_zero] at hlow
        exact hlow.symm
      rcases hp.eq_or_lt with h' | h'
      · rw [← h', zero_mul] at hlow
        exact hlow.symm
      linarith only [hlow,hhigh,mul_lt_mul_of_pos_left (t.β_order h).2 h']
    · rcases t.x0.eq_or_lt with h | h
      · rw [← h, (static c).1, zero_mul]
      rcases hp.eq_or_lt with h' | h'
      · rw [← h', mul_zero]
      linarith only [hlow,hhigh,mul_lt_mul_of_pos_left (t.β_order h).2 h']

namespace Window
variable (w : Window x c ω p)
include w

theorem ω_pos : 0 < ω :=
  lt_trans (mul_pos w.prograde (w.toTriangle.β_order w.rotating).1) w.lower

theorem A_pos : 0 < A x c ω p := by
  rw [w.toTriangle.exchanged_A]
  exact mul_pos w.toTriangle.dMinus_pos (sub_pos.mpr w.lower)

theorem B_neg : B x c ω p < 0 := by
  rw [w.toTriangle.exchanged_B]
  exact mul_neg_of_pos_of_neg w.toTriangle.dPlus_pos (sub_neg.mpr w.upper)

theorem ξx_pos : 0 < ξ x c x ω p := by
  have t := w.toTriangle
  have := t.h_nn
  have hl := lt_trans w.upper (mul_lt_mul_of_pos_left (t.β_caps w.rotating).2 w.prograde)
  rw [← mul_div_assoc, lt_div_iff₀ (by positivity)] at hl
  have hx : x^2 < 1 := by nlinarith only [t.x1, t.x0]
  have hw := mul_lt_mul_of_pos_right hx w.ω_pos
  unfold ξ res
  rw [D'_x]
  apply div_pos_of_neg_of_neg
  · linarith only [hl, hw]
  · have := t.d_pos
    have := t.x0
    have := sub_pos.mpr t.x1
    have := sub_pos.mpr (lt_trans t.x1 t.c1)
    exact div_neg_of_neg_of_pos (neg_neg_of_pos (by positivity)) t.W_pos

theorem ξd_pos : 0 < ξ x c (-d x c) ω p := by
  have t := w.toTriangle
  have := t.h_nn
  have := t.d_pos
  have := t.x0
  have := t.c0
  have hl := lt_trans (mul_lt_mul_of_pos_left (t.β_caps w.rotating).1 w.prograde) w.lower
  rw [← mul_div_assoc, div_lt_iff₀ (by positivity)] at hl
  unfold ξ res
  rw [D'_neg, neg_sq]
  exact div_pos (by linarith only [hl]) (div_pos (by positivity) t.W_pos)

theorem U_pos : 0 < U x c ω p :=
  mul_pos (mul_pos (mul_pos (by norm_num) (lt_trans zero_lt_one w.toTriangle.Z_gt))
    w.ξx_pos) w.ξd_pos

theorem Q_pos : 0 < Q x c ω p :=
  sub_pos.mpr (lt_trans w.B_neg (mul_pos (lt_trans zero_lt_one w.toTriangle.Z_gt) w.A_pos))

theorem q_linear (y : ℝ) :
    Z x c*A x c ω p*(y-1)+B x c ω p*(Z x c-y) = Q x c ω p*(y-o x c ω p) := by
  unfold o
  rw [mul_sub (Q x c ω p), mul_div_cancel₀ _ w.Q_pos.ne']
  unfold Q
  ring

theorem o_bounds : 1 < o x c ω p ∧ o x c ω p < Z x c := by
  have hz := w.toTriangle.Z_gt
  constructor
  · apply (lt_div_iff₀ w.Q_pos).mpr
    unfold Q
    linarith only [mul_neg_of_pos_of_neg (sub_pos.mpr hz) w.B_neg]
  · apply (div_lt_iff₀ w.Q_pos).mpr
    unfold Q
    linarith only [mul_pos (lt_trans zero_lt_one hz) (mul_pos (sub_pos.mpr hz) w.A_pos)]

theorem frequency_bounds :
    2*α x c ≤ 2*h x c*X x c / DMinus x c ∧
    2*h x c*X x c / DMinus x c < a x c*ω/p ∧
    a x c*ω/p < h x c * X x c/(1+h x c) ∧ h x c * X x c/(1+h x c) < 1/2 := by
  rw [mul_div_assoc (a x c) ω p]
  apply w.toTriangle.angular_window w.rotating
  · rw [lt_div_iff₀ w.prograde, mul_comm]
    exact w.lower
  · rw [div_lt_iff₀ w.prograde, mul_comm]
    exact w.upper


theorem residue_difference :
    ξ x c x ω p - ξ x c (-d x c) ω p = A x c ω p-B x c ω p := by
  unfold A B
  linarith only [w.toTriangle.residue_sum ω p]

end Window

namespace Triangle
variable (t : Triangle x c)
include t

theorem Z_margin : 2*D₀ x c - N x c*(2*Z x c-1) = 3*(1+x)^2 := by
  rw [t.Z_eq]
  have := t.N_pos
  field_simp
  unfold D₀ N d
  ring

theorem endpoint_bound : (2*Z x c-1)/n x c < 2 := by
  have := t.N_pos
  have := t.W_pos
  have hmargin := t.Z_margin
  unfold n
  field_simp
  linarith only [hmargin, t.W_eq, t.h_nn, sq_pos_of_pos (add_pos_of_pos_of_nonneg
    (zero_lt_one : (0:ℝ) < 1) t.x0)]

theorem T_lt : δ x c/n x c < 1 := by
  have hb := (div_lt_iff₀ t.n_pos).mp t.endpoint_bound
  unfold Z at hb
  exact (div_lt_iff₀ t.n_pos).mpr (by linarith only [hb])

end Triangle
end KdsAll.Geometry
