import Mathlib
open MeasureTheory Set
noncomputable section
namespace Hair
set_option maxHeartbeats 1600000

def w (d x : ℝ) := x^3*(d-x)^3
def w1 (d x : ℝ) := 3*d^3*x^2-12*d^2*x^3+15*d*x^4-6*x^5
def w2 (d x : ℝ) := 6*d^3*x-36*d^2*x^2+60*d*x^3-30*x^4
def w3 (d x : ℝ) := 6*d^3-72*d^2*x+180*d*x^2-120*x^3
def iw (d x : ℝ) := d^3*x^4/4-3*d^2*x^5/5+d*x^6/2-x^7/7
def iq (d x : ℝ) := 36*d^6*x-432*d^5*x^2+2448*d^4*x^3-6840*d^3*x^4+
  9936*d^2*x^5-7200*d*x^6+14400*x^7/7

theorem dw (d x : ℝ) : HasDerivAt (w d) (w1 d x) x := by
  have t := hasDerivAt_id' x
  unfold w w1
  convert ((t.fun_pow 3).fun_mul ((t.const_sub d).fun_pow 3)) using 1; norm_num; ring

theorem dw1 (d x : ℝ) : HasDerivAt (w1 d) (w2 d x) x := by
  have t := hasDerivAt_id' x
  unfold w1 w2
  convert (((((t.fun_pow 2).const_mul (3*d^3)).fun_sub
    ((t.fun_pow 3).const_mul (12*d^2))).fun_add
    ((t.fun_pow 4).const_mul (15*d))).fun_sub ((t.fun_pow 5).const_mul 6)) using 1; norm_num; ring

theorem dw2 (d x : ℝ) : HasDerivAt (w2 d) (w3 d x) x := by
  have t := hasDerivAt_id' x
  unfold w2 w3
  convert ((((t.const_mul (6*d^3)).fun_sub
    ((t.fun_pow 2).const_mul (36*d^2))).fun_add
    ((t.fun_pow 3).const_mul (60*d))).fun_sub ((t.fun_pow 4).const_mul 30)) using 1; norm_num; ring

theorem diw (d x : ℝ) : HasDerivAt (iw d) (w d x) x := by
  have t := hasDerivAt_id' x
  unfold iw w
  convert ((((((t.fun_pow 4).const_mul (d^3)).div_const 4).fun_sub
    (((t.fun_pow 5).const_mul (3*d^2)).div_const 5)).fun_add
    (((t.fun_pow 6).const_mul d).div_const 2)).fun_sub ((t.fun_pow 7).div_const 7)) using 1; norm_num; ring

theorem diq (d x : ℝ) : HasDerivAt (iq d) ((w3 d x)^2) x := by
  have t := hasDerivAt_id' x
  unfold iq w3
  convert (((((((t.const_mul (36*d^6)).fun_sub
    ((t.fun_pow 2).const_mul (432*d^5))).fun_add
    ((t.fun_pow 3).const_mul (2448*d^4))).fun_sub
    ((t.fun_pow 4).const_mul (6840*d^3))).fun_add
    ((t.fun_pow 5).const_mul (9936*d^2))).fun_sub
    ((t.fun_pow 6).const_mul (7200*d))).fun_add
    (((t.fun_pow 7).const_mul 14400).div_const 7)) using 1; norm_num; ring

theorem bump_mass (d : ℝ) : iw d d - iw d 0 = d^7/140 := by unfold iw; ring
theorem test_mass (d : ℝ) : iq d d - iq d 0 = 36*d^7/7 := by unfold iq; ring

def witness (d p : ℝ) (f g k : ℝ → ℝ) (x : ℝ) :=
  (-2*(p/1440))*(w d x*k x - w1 d x*g x + w2 d x*f x) +
  (p/1440*p)*iw d x - (p/1440)^2*iq d x

def density (d p : ℝ) (f j : ℝ → ℝ) (x : ℝ) :=
  (-2*(p/1440))*(w d x*j x + w3 d x*f x) +
  (p/1440*p)*w d x - (p/1440)^2*(w3 d x)^2

variable {f g k j u : ℝ → ℝ} {d p B D : ℝ}
theorem witness_deriv (d p x : ℝ) (hf : HasDerivAt f (g x) x)
    (hg : HasDerivAt g (k x) x) (hk : HasDerivAt k (j x) x) :
    HasDerivAt (witness d p f g k) (density d p f j x) x := by
  have h := ((((dw d x).fun_mul hk).fun_sub ((dw1 d x).fun_mul hg)).fun_add
    ((dw2 d x).fun_mul hf)).const_mul (-2*(p/1440))
  unfold witness density
  convert ((h.fun_add ((diw d x).const_mul (p/1440*p))).fun_sub
    ((diq d x).const_mul ((p/1440)^2))) using 1; ring

theorem witness_ends (d p : ℝ) (f g k : ℝ → ℝ) :
    witness d p f g k d - witness d p f g k 0 = p^2*d^7/403200 := by
  unfold witness w w1 w2 iw iq
  ring

theorem test_le (hp : 0 ≤ p) {x : ℝ} (hx : x ∈ Icc 0 d) (hj : p/2 ≤ j x) :
    density d p f j x ≤ f x ^ 2 := by
  have hw : 0 ≤ w d x := mul_nonneg (pow_nonneg hx.1 _) (pow_nonneg (sub_nonneg.mpr hx.2) _)
  have he := mul_nonneg (mul_nonneg hp hw) (sub_nonneg.mpr hj)
  unfold density
  nlinarith only [he, sq_nonneg (f x + p/1440*w3 d x)]

theorem persistence (hp : 0 ≤ p) (hB : 0 < B) (hd : d = p/(2*B)) (h0 : j 0 = p)
    (hj : ∀ x ∈ Icc 0 d, HasDerivAt j (u x) x) (hu : ∀ x ∈ Icc 0 d, |u x| ≤ B)
    (x : ℝ) (hx : x ∈ Icc 0 d) : p/2 ≤ j x := by
  have hd0 : 0 ≤ d := by rw [hd]; positivity
  have h := (convex_Icc (0:ℝ) d).norm_image_sub_le_of_norm_hasDerivWithin_le
    (fun y hy => (hj y hy).hasDerivWithinAt) (fun y hy => by simpa using hu y hy)
    (left_mem_Icc.mpr hd0) hx
  rw [Real.norm_eq_abs, Real.norm_eq_abs, sub_zero, abs_of_nonneg hx.1,h0] at h
  have hbd : B*d = p/2 := by rw [hd]; field_simp
  linarith [(abs_le.mp h).1,mul_le_mul_of_nonneg_left hx.2 hB.le]

theorem local_L2 (hp : 0 ≤ p) (hd : 0 ≤ d)
    (hf : ∀ x ∈ Icc 0 d, HasDerivAt f (g x) x)
    (hg : ∀ x ∈ Icc 0 d, HasDerivAt g (k x) x)
    (hk : ∀ x ∈ Icc 0 d, HasDerivAt k (j x) x)
    (hl : ∀ x ∈ Icc 0 d, p/2 ≤ j x) :
    p^2*d^7/403200 ≤ ∫ x in (0:ℝ)..d, f x ^ 2 := by
  have h : ∀ x ∈ Icc 0 d, HasDerivAt (witness d p f g k) (density d p f j x) x :=
    fun x hx => witness_deriv d p x (hf x hx) (hg x hx) (hk x hx)
  have hc : ContinuousOn f (Icc 0 d) := fun x hx => (hf x hx).continuousAt.continuousWithinAt
  rw [← witness_ends d p f g k]
  exact intervalIntegral.sub_le_integral_of_hasDeriv_right_of_le (g' := density d p f j) hd
    (fun x hx => (h x hx).continuousAt.continuousWithinAt)
    (fun x hx => (h x (Ioo_subset_Icc_self hx)).hasDerivWithinAt)
    ((hc.pow 2).integrableOn_Icc)
    (fun x hx => test_le hp (Ioo_subset_Icc_self hx) (hl x (Ioo_subset_Icc_self hx)))

theorem derivative_bound (hp : 0 ≤ p) (hB : 0 < B) (hd : d = p/(2*B)) (h0 : j 0 = p)
    (hf : ∀ x ∈ Icc 0 d, HasDerivAt f (g x) x)
    (hg : ∀ x ∈ Icc 0 d, HasDerivAt g (k x) x)
    (hk : ∀ x ∈ Icc 0 d, HasDerivAt k (j x) x)
    (hj : ∀ x ∈ Icc 0 d, HasDerivAt j (u x) x)
    (hu : ∀ x ∈ Icc 0 d, |u x| ≤ B)
    (energy : 3*(∫ x in (0:ℝ)..d, f x ^ 2) ≤ 9216*Real.pi*D) :
    p^9/(158544691200*Real.pi*B^7) ≤ D := by
  have h := local_L2 hp (by rw [hd]; positivity) hf hg hk (persistence hp hB hd h0 hj hu)
  calc
    _ = 3*(p^2*d^7/403200)/(9216*Real.pi) := by
      rw [hd]
      field_simp
      ring
    _ ≤ D := by apply (div_le_iff₀ (by positivity : 0 < 9216*Real.pi)).2; linarith
end Hair

