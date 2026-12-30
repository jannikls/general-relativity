module
public import FluxCore

@[expose] public section
open Real MeasureTheory Set Filter Topology
open Complex (normSq)
open scoped ComplexConjugate
noncomputable section
namespace FluxCore

/- W is the removable quotient p/sinh(d p). -/
def W (d p : ℝ) := 1 / sh d p

theorem W_zero (d : ℝ) : W d 0 = 1/d := by
  rw [W, sh_zero]

theorem W_at (d p : ℝ) (hp : p ≠ 0) : W d p = p / sinh (d*p) := by
  rw [W, sh_at d p hp, div_div_eq_mul_div, one_mul]

theorem W_cont (d : ℝ) (hd : 0 < d) : Continuous (W d) := by
  exact continuous_const.div (sh_cont d) (fun p => sh_ne d p hd.ne')

theorem W_pos (d p : ℝ) (hd : 0 < d) : 0 < W d p := by
  rcases lt_trichotomy p 0 with h|h|h
  · rw [W_at _ _ h.ne]
    exact div_pos_of_neg_of_neg h (sinh_neg_iff.mpr (mul_neg_of_pos_of_neg hd h))
  · rw [h, W_zero]
    positivity
  · rw [W_at _ _ h.ne']
    exact div_pos h (sinh_pos_iff.mpr (mul_pos hd h))

theorem W_sinh (d p : ℝ) (hd : 0 < d) : W d p * sinh (d*p) = p := by
  by_cases hp : p = 0
  · simp [hp]
  rw [W_at _ _ hp, div_mul_cancel₀ _ (sinh_ne_zero.mpr (mul_ne_zero hd.ne' hp))]

theorem thermal_pair (d p : ℝ) (hd : 0 < d) :
    2*bose (2*d) p = W d p * exp (-(d*p)) := by
  by_cases hp : p = 0
  · rw [hp, bose_zero, W_zero, mul_zero, neg_zero, exp_zero]
    field_simp
  have hn := exp_ne_zero (d*p)
  have he := exp_gap _ (mul_ne_zero hd.ne' hp)
  have hs := sinh_ne_zero.mpr (mul_ne_zero hd.ne' hp)
  rw [← bose_sub _ _ hp, W_at d p hp]
  rw [sinh_eq] at hs ⊢
  field_simp
  rw [exp_neg]
  field_simp

theorem bose_flip (d p : ℝ) (hd : 0 < d) : bose (2*d) (-p) = p + bose (2*d) p := by
  by_cases hp : p = 0
  · simp [hp]
  have hw : W d (-p) = W d p := by
    rw [W_at _ _ (neg_ne_zero.mpr hp), W_at _ _ hp, mul_neg, sinh_neg, neg_div_neg_eq]
  have hm := thermal_pair d (-p) hd
  rw [hw, mul_neg, neg_neg] at hm
  have hs := W_sinh d p hd
  rw [sinh_eq] at hs
  linarith [thermal_pair d p hd]

def Iv (d p q z : ℝ) (X Y : ℂ) :=
  2 * (normSq (X + z • Y) / (q*(1-z^2)) - bose (2*d) p)

theorem swap_square (z : ℝ) (X Y : ℂ) :
    normSq (X + z • Y) - normSq (Y + z • X) =
    (1-z^2) * (normSq X - normSq Y) := by
  simp only [Complex.normSq_add, Complex.real_smul,
    Complex.normSq_ofReal, map_mul, Complex.conj_ofReal, Complex.mul_re,
    Complex.mul_im, Complex.ofReal_re, Complex.ofReal_im, Complex.conj_re, Complex.conj_im]
  ring

theorem signed_denominator (c q : ℝ) (hc : 0 < c) (hq : q ≠ 0) :
    0 < q * (1 - exp (-(c*q))^2) := by
  rcases lt_or_gt_of_ne hq with h|h
  · apply mul_pos_of_neg_of_neg h
    have hg := one_lt_exp_iff.mpr (neg_pos.mpr (mul_neg_of_pos_of_neg hc h))
    nlinarith
  · apply mul_pos h
    have hg := exp_lt_one_iff.mpr (neg_neg_of_pos (mul_pos hc h))
    nlinarith [exp_pos (-(c*q))]

theorem signed_loss (d p q z : ℝ) (U X Y : ℂ) (hd : 0 < d)
    (denom : 0 < q*(1-z^2)) (interior : normSq U - normSq X = q*p)
    (exterior : 0 ≤ (normSq U - normSq Y)/q) :
    -2*bose (2*d) |p| ≤ Iv d p q z X Y := by
  unfold Iv
  rcases le_total 0 p with h|h
  · rw [abs_of_nonneg h]
    linarith [div_nonneg (Complex.normSq_nonneg (X + z • Y)) denom.le]
  rw [abs_of_nonpos h, bose_flip d p hd]
  have hq := left_ne_zero_of_mul denom.ne'
  have hz := right_ne_zero_of_mul denom.ne'
  have hswap : normSq (X + z • Y) / (q*(1-z^2)) =
      normSq (Y + z • X) / (q*(1-z^2)) + (normSq U - normSq Y)/q - p := by
    rw [show normSq U = q*p + normSq X by linarith]
    field_simp
    linarith [swap_square z X Y]
  linarith [div_nonneg (Complex.normSq_nonneg (Y + z • X)) denom.le]

theorem upper_cancel (d p q Je : ℝ) (U X : ℂ)
    (hd : 0 < d) (hp : p ≠ 0) (hq : q ≠ 0)
    (interior : normSq U - normSq X = q*p)
    (upper : p*Je = exp (d*p)*normSq X - exp (-(d*p))*normSq U) :
    2*(normSq X/q - bose (2*d) p) = W d p * (Je/q) := by
  have hs := W_sinh d p hd
  rw [sinh_eq] at hs
  rw [mul_sub, thermal_pair d p hd]
  have ident : 2*normSq X - W d p * exp (-(d*p)) * q = W d p * Je := by
    apply mul_left_cancel₀ hp
    linear_combination -W d p * upper - 2*normSq X * hs +
      W d p * exp (-(d*p)) * interior
  rw [← mul_div_assoc, ← mul_div_assoc, ← ident, sub_div, mul_div_cancel_right₀ _ hq]

theorem support_square (z A B : ℝ) (U X Y : ℂ)
    (inv : A*B = 1) :
    normSq (X + z • Y) - (1-z*A)*(normSq X - z*B*normSq U) =
      z*B*normSq (A • X + Y) + z*(B-z)*(normSq U - normSq Y) := by
  rw [Complex.normSq_add, Complex.normSq_add, Complex.real_smul, Complex.real_smul,
    Complex.normSq_mul, Complex.normSq_mul, Complex.normSq_ofReal, Complex.normSq_ofReal,
    map_mul, Complex.conj_ofReal, mul_left_comm X, Complex.re_ofReal_mul, mul_assoc (A : ℂ),
    Complex.re_ofReal_mul]
  linear_combination (-z*A*normSq X - z^2*normSq U - 2*z*(X * conj Y).re) * inv

theorem support_bound (z A B : ℝ) (U X Y : ℂ)
    (inv : A*B = 1) (hz : 0 ≤ z) (hb : z ≤ B) (ext : normSq Y ≤ normSq U) :
    (1-z*A)*(normSq X - z*B*normSq U) ≤ normSq (X + z • Y) := by
  rw [← sub_nonneg, support_square z A B U X Y inv]
  exact add_nonneg (mul_nonneg (mul_nonneg hz (hz.trans hb)) (Complex.normSq_nonneg _))
    (mul_nonneg (mul_nonneg hz (sub_nonneg.mpr hb)) (sub_nonneg.mpr ext))

theorem support_algebra (z A B p q w u v : ℝ) (inv : A*B = 1)
    (pair : w*((A-B)/2) = p) (interior : u - v = q*p) :
    2*(1-z*A)*(v-z*B*u) - q*(1-z^2)*w*B =
      (1-z*A)*(1-z*B)*(2*v-q*w*B) + q*w*(-2*z+z^2*(A+B)) := by
  rw [show u = v + q*p by linarith, ← pair]
  linear_combination q*w*(z^2*A-2*z)*inv

theorem upper_support (d p q z : ℝ) (U X Y : ℂ)
    (hd : 0 < d) (hq : 0 < q) (hz : 0 ≤ z) (h1 : z < 1)
    (hb : z ≤ exp (-(d*p)))
    (interior : normSq U - normSq X = q*p) (ext : normSq Y ≤ normSq U) :
    (1-z*exp (d*p))*(1-z*exp (-(d*p)))*(2*(normSq X/q - bose (2*d) p)) +
      W d p * (-2*z+z^2*(exp (d*p)+exp (-(d*p)))) ≤ (1-z^2)*Iv d p q z X Y := by
  have inv : exp (d*p) * exp (-(d*p)) = 1 := by rw [← exp_add, add_neg_cancel, exp_zero]
  have hs := W_sinh d p hd
  rw [sinh_eq] at hs
  have h := support_algebra z _ _ p q _ _ _ inv hs interior
  have hg := support_bound z _ _ U X Y inv hz hb ext
  have hn : 1-z^2 ≠ 0 := by nlinarith
  have clear (v t : ℝ) (ht : t ≠ 0) :
      t*(2*(v/t - bose (2*d) p)) = 2*v - t*W d p*exp (-(d*p)) := by
    rw [mul_sub, thermal_pair d p hd, mul_sub, mul_left_comm t, mul_div_cancel₀ _ ht, mul_assoc]
  apply (mul_le_mul_iff_right₀ hq).mp
  rw [Iv, mul_add, mul_left_comm q, clear _ _ hq.ne', ← mul_assoc q, ←h, ← mul_assoc q,
    clear _ _ (mul_ne_zero hq.ne' hn)]
  linarith

theorem attenuation (x y : ℝ) (hx : 0 < x) (hxy : |y| ≤ x) :
    (1-exp (-x)*exp y)*(1-exp (-x)*exp (-y)) ∈ Icc 0 (1-exp (-x)^2) := by
  have ha := (abs_le.mp hxy).2
  have hb := (abs_le.mp hxy).1
  have hz : exp (-x) ≤ 1 := (exp_lt_one_iff.mpr (neg_lt_zero.mpr hx)).le
  constructor
  · apply mul_nonneg <;> rw [sub_nonneg, ← exp_add, exp_le_one_iff] <;> linarith
  have hi : exp y * exp (-y) = 1 := by rw [← exp_add, add_neg_cancel, exp_zero]
  have hc := one_le_cosh y
  rw [cosh_eq] at hc
  have hg := mul_nonneg (exp_pos (-x)).le
    (show 0 ≤ exp y + exp (-y) - 2*exp (-x) by linarith)
  linear_combination exp (-x)^2*hi + hg

theorem lower_from_upper (d p q x E : ℝ) (U X Y : ℂ)
    (hd : 0 < d) (hq : 0 < q) (hx : 0 < x) (hxy : |d*p| ≤ x)
    (interior : normSq U - normSq X = q*p) (ext : normSq Y ≤ normSq U)
    (he : 0 ≤ E) (loss : -W d p * E ≤ 2*(normSq X/q - bose (2*d) p)) :
    -W d p * (E + 1/sinh x) ≤ Iv d p q (exp (-x)) X Y := by
  have hs := attenuation x (d*p) hx hxy
  have hz := exp_pos (-x)
  have h1 := exp_lt_one_iff.mpr (neg_lt_zero.mpr hx)
  have hb := exp_le_exp.mpr (neg_le_neg (abs_le.mp hxy).2)
  have hi := upper_support _ _ _ _ _ _ _ hd hq hz.le h1 hb interior ext
  have hw := (W_pos d p hd).le
  have hsq : 0 < 1-exp (-x)^2 := by nlinarith
  have hratio : (1-exp (-x)^2)*(1/sinh x) = 2*exp (-x) := by
    have hn := (sinh_pos_iff.mpr hx).ne'
    rw [← mul_div_assoc, mul_one, div_eq_iff hn, sinh_eq, exp_neg]
    have hn' := exp_ne_zero x
    field_simp
  have hmul := mul_le_mul_of_nonneg_left loss hs.1
  have he' := mul_le_mul_of_nonpos_right hs.2 (mul_nonpos_of_nonpos_of_nonneg
    (neg_nonpos.mpr hw) he)
  have hpos : 0 ≤ W d p * (exp (-x)^2 * (exp (d*p) + exp (-(d*p)))) := by positivity
  apply (mul_le_mul_iff_right₀ hsq).mp
  linear_combination hi + hmul + he' + hpos - W d p * hratio

theorem current_loss (d p q x Je E : ℝ) (U X Y : ℂ)
    (hd : 0 < d) (hq : 0 < q) (hp : p ≠ 0) (hx : 0 < x) (hxy : |d*p| ≤ x)
    (interior : normSq U - normSq X = q*p) (ext : normSq Y ≤ normSq U)
    (upper : p*Je = exp (d*p)*normSq X - exp (-(d*p))*normSq U)
    (he : 0 ≤ E) (loss : -E ≤ Je/q) :
    -W d p * (E + 1/sinh x) ≤ Iv d p q (exp (-x)) X Y := by
  apply lower_from_upper d p q x E U X Y hd hq hx hxy interior ext he
  rw [upper_cancel _ _ _ _ _ _ hd hp hq.ne' interior upper, neg_mul, ← mul_neg]
  exact mul_le_mul_of_nonneg_left loss (W_pos d p hd).le

theorem trace_current (p q x y a b Je : ℝ)
    (hq : q ≠ 0) (interior : p*(a - b) = q) (upper : Je = p*(exp y*b - exp (-y)*a)) :
    cosh x * cosh y - sinh x * sinh y * (p*(a+b)/q) =
      exp (-x)*cosh y - sinh x * (Je/q) := by
  rw [upper, cosh_eq, cosh_eq, sinh_eq, sinh_eq]
  field_simp
  rw [←interior]
  ring

theorem trace_bound (d p q x Je L : ℝ) (U X Y : ℂ)
    (hd : 0 < d) (hq : 0 < q) (hp : p ≠ 0) (hx : 0 < x) (hxy : |d*p| ≤ x)
    (interior : normSq U - normSq X = q*p) (ext : normSq Y ≤ normSq U)
    (upper : p*Je = exp (d*p)*normSq X - exp (-(d*p))*normSq U)
    (trace_le : exp (-x)*cosh (d*p) - sinh x * (Je/q) ≤ cosh L) :
    -W d p * ((cosh L + 1)/sinh x) ≤ Iv d p q (exp (-x)) X Y := by
  have hs := sinh_pos_iff.mpr hx
  have he : 0 ≤ cosh L / sinh x := div_nonneg (cosh_pos L).le hs.le
  have hj : -(cosh L / sinh x) ≤ Je/q := by
    rw [← neg_div, div_le_iff₀ hs]
    linarith [mul_pos (exp_pos (-x)) (cosh_pos (d*p))]
  rw [add_div]
  exact current_loss _ _ _ _ _ _ _ _ _ hd hq hp hx hxy interior ext upper he hj


/- A finite, exact integral partition. The window uses signed m. The
   complement includes the low frequency strip and all odd parity modes. -/
abbrev Window := ℕ → ℤ → Set ℝ
def narrow (d Ω : ℝ) : Window := fun l m =>
  if Even (l + m.natAbs) then
    Ioi (4/1000) ∩ {w : ℝ | |w - m*Ω| < (40 + 6*log (l + 1/2 : ℝ))/(2*d)}
  else ∅

theorem narrow_meas (d Ω : ℝ) (l : ℕ) (m : ℤ) :
    MeasurableSet (narrow d Ω l m) := by
  unfold narrow
  split
  · exact measurableSet_Ioi.inter (measurableSet_lt
      ((measurable_id.sub measurable_const).abs) measurable_const)
  · exact MeasurableSet.empty

def block (f : Modes) (t : ℝ) (A : Window) (k n : ℕ) :=
  ∑ j ∈ Finset.range n, ∑ m ∈ ms (k+j), ∫ w in A (k+j) m, f (k+j) m t w ∂freq

def partialFlux (f : Modes) (t : ℝ) (n : ℕ) :=
  ∑ l ∈ Finset.range n, shell f l t

def infiniteEnd (f : Modes) (t : ℝ) (n : ℕ) :=
  ∑' j, shell f (j+n) t

theorem degree_split (f : Modes) (g : Envelope) (h : Dom f g)
    (t : ℝ) (ht : t ∈ band) (k n : ℕ) (A : Window) (ha : ∀ l m, MeasurableSet (A l m)) :
    total f t = partialFlux f t k + (block f t A k n +
      block f t (fun l m => (A l m)ᶜ) k n) + infiniteEnd f t (k+n) := by
  have hf : Summable (fun l => shell f l t) :=
    h.finite.of_norm_bounded (fun l => shell_le f g h l t ht)
  rw [total, ← hf.sum_add_tsum_nat_add (k+n), Finset.sum_range_add, infiniteEnd,
    partialFlux, block, block, ← Finset.sum_add_distrib]
  congr 2
  apply Finset.sum_congr rfl
  intro j _
  rw [shell, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun m hm =>
    (integral_add_compl (ha (k+j) m) (mode_integrable f g h (k+j) m hm t ht)).symm

theorem block_split (f : Modes) (t : ℝ) (k n r : ℕ) (A : Window) :
    block f t A k (n+r) = block f t A k n + block f t A (k+n) r := by
  simp only [block, Finset.sum_range_add, Nat.add_assoc]

theorem block_select (f : Modes) (g : Envelope) (h : Dom f g)
    (t : ℝ) (ht : t ∈ band) (k n : ℕ) (A C : Window)
    (ha : ∀ l m, MeasurableSet (A l m)) (hc : ∀ l m, MeasurableSet (C l m)) :
    block f t A k n = block f t (fun l m => A l m ∩ C l m) k n +
      block f t (fun l m => A l m \ C l m) k n := by
  rw [block, block, block, ← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro j _
  rw [← Finset.sum_add_distrib]
  apply Finset.sum_congr rfl
  intro m hm
  have hi := mode_integrable f g h (k+j) m hm t ht
  have hd : Disjoint (A (k+j) m ∩ C (k+j) m) (A (k+j) m \ C (k+j) m) := by
    exact disjoint_left.mpr fun _ h1 h2 => h2.2 h1.2
  rw [← setIntegral_union hd ((ha _ _).diff (hc _ _)) hi.integrableOn hi.integrableOn,
      inter_union_sdiff]

theorem block_lower (f : Modes) (t : ℝ) (k n : ℕ) (A : Window) (b : ℕ → ℤ → ℝ)
    (lower : ∀ l, k ≤ l → l < k+n → ∀ m ∈ ms l,
      b l m ≤ ∫ w in A l m, f l m t w ∂freq) :
    ∑ j ∈ Finset.range n, ∑ m ∈ ms (k+j), b (k+j) m ≤ block f t A k n := by
  apply Finset.sum_le_sum
  intro j hj
  apply Finset.sum_le_sum
  intro m hm
  exact lower _ (Nat.le_add_right k j) (Nat.add_lt_add_left (Finset.mem_range.mp hj) k) m hm


inductive Spin where
  | a90 | a95 | a99

def spin : Spin → ℝ
  | .a90 => 90/100
  | .a95 => 95/100
  | .a99 => 99/100

def targetWindow (s : Spin) : Window :=
  let d := Real.sqrt (1 - spin s ^ 2)
  narrow (2*π*(1-d)/d) (spin s/(2*(1-d)))

def count : ℕ := 10^17 - 6

theorem coverage : 6 + count = 10^17 := by
  norm_num [count]

def lowEquator : Spin → ℝ
  | .a90 => 223612081 / 10^13
  | .a95 => 306274241 / 10^13
  | .a99 => 144856670 / 10^13

def upperPole : Spin → ℝ
  | .a90 => -232381785809855521 / 10^23
  | .a95 => -815408414495 / 10^18
  | .a99 => -16686034401 / 10^18

def tolerance : Spin → ℝ
  | .a90 => 22361 / 10^9
  | .a95 => 30627 / 10^9
  | .a99 => 14485 / 10^9

def RB (s : Spin) (f : Modes) :=
  block f (π/2) (targetWindow s) 6 count

def omitted (s : Spin) (f : Modes) :=
  block f (π/2) (fun l m => (targetWindow s l m)ᶜ) 6 count

theorem at_equator (f : Modes) (g : Envelope) (h : Dom f g) (s : Spin) :
    total f (π/2) = partialFlux f (π/2) 6 + (RB s f + omitted s f) +
      infiniteEnd f (π/2) (10^17) := by
  have ht : π/2 ∈ band := ⟨by positivity, le_rfl⟩
  have hs := degree_split f g h _ ht 6 count (targetWindow s) (narrow_meas _ _)
  rw [coverage] at hs
  change total f (π/2) = partialFlux f (π/2) 6 + (RB s f + omitted s f) +
      infiniteEnd f (π/2) (10^17) at hs
  linarith only [hs]

theorem finite_and_tail (s : Spin) (f : Modes) (N R : ℕ) (u v : ℝ)
    (cover : N + R = count)
    (finite : u ≤ block f (π/2) (targetWindow s) 6 N)
    (tail : -v ≤ block f (π/2) (targetWindow s) (6+N) R)
    (budget : v - u ≤ tolerance s) :
    -tolerance s ≤ RB s f := by
  rw [RB, ←cover, block_split]
  linarith

theorem finite_and_residual (s : Spin) (f : Modes) (g : Envelope) (h : Dom f g)
    (C : Window) (hc : ∀ l m, MeasurableSet (C l m)) (u v : ℝ)
    (finite : u ≤ block f (π/2) (fun l m => targetWindow s l m ∩ C l m) 6 count)
    (residual : -v ≤ block f (π/2) (fun l m => targetWindow s l m \ C l m) 6 count)
    (budget : v - u ≤ tolerance s) :
    -tolerance s ≤ RB s f := by
  have ht : π/2 ∈ band := ⟨by positivity, le_rfl⟩
  rw [RB, block_select _ _ h _ ht _ _ (targetWindow s) C (narrow_meas _ _) hc]
  linarith

theorem margin (s : Spin) :
    upperPole s < 0 ∧ 0 < lowEquator s - tolerance s - 1/10^16 - 9/10^20 - 24/10^28 := by
  cases s <;> norm_num [upperPole, lowEquator, tolerance]

theorem omission (far ir : ℝ)
    (hfar : -1/10^16 ≤ far) (hir : -9/10^20 ≤ ir) :
    -1/10^16 - 9/10^20 ≤ far + ir := by
  linarith

structure InitialInputs (s : Spin) (f : Modes) (g : Envelope) : Prop where
  dom : Dom f g
  pole : total f 0 ≤ upperPole s
  low : lowEquator s ≤ partialFlux f (π/2) 6
  outside : -1/10^16 - 9/10^20 ≤ omitted s f
  high : -24/10^28 ≤ infiniteEnd f (π/2) (10^17)

def Opposite (f : Modes) :=
  total f 0 < 0 ∧ 0 < total f (π/2) ∧ ∃ t ∈ Ioo (0 : ℝ) (π/2), total f t = 0

theorem all_sign (s : Spin) (f : Modes) (g : Envelope)
    (h : InitialInputs s f g) (remaining : -tolerance s ≤ RB s f) :
    total f 0 < 0 ∧ 0 < total f (π/2) := by
  constructor
  · exact h.pole.trans_lt (margin s).1
  rw [at_equator f g h.dom s]
  linarith only [h.low, remaining, h.outside, h.high, (margin s).2]

theorem angular_crossing (f : Modes) (g : Envelope) (h : Dom f g)
    (a b : ℝ) (ha : 0 ≤ a) (hab : a ≤ b) (hb : b ≤ π/2)
    (left : total f a < 0) (right : 0 < total f b) :
    ∃ t ∈ Ioo a b, total f t = 0 := by
  exact intermediate_value_Ioo hab ((all_cont f g h).mono (Icc_subset_Icc ha hb))
    (show (0 : ℝ) ∈ Ioo (total f a) (total f b) from ⟨left, right⟩)

theorem all_crossing (s : Spin) (f : Modes) (g : Envelope)
    (h : InitialInputs s f g) (remaining : -tolerance s ≤ RB s f) : Opposite f := by
  obtain ⟨hn, hp⟩ := all_sign s f g h remaining
  exact ⟨hn, hp, angular_crossing f g h.dom _ _ le_rfl (by positivity) le_rfl hn hp⟩

theorem simultaneous (f : Spin → Modes) (g : Spin → Envelope)
    (h : ∀ s, InitialInputs s (f s) (g s))
    (h90 : -22361 / 10^9 ≤ RB .a90 (f .a90))
    (h95 : -30627 / 10^9 ≤ RB .a95 (f .a95))
    (h99 : -14485 / 10^9 ≤ RB .a99 (f .a99)) :
    ∀ s, Opposite (f s) := by
  intro s
  apply all_crossing s _ _ (h s)
  cases s
  · simpa only [tolerance, neg_div] using h90
  · simpa only [tolerance, neg_div] using h95
  · simpa only [tolerance, neg_div] using h99

theorem cutoff_reversal (f : Modes)
    (l3 : partialFlux f (π/2) 4 ≤ -134288143/10^13)
    (l4 : 30235137/10^13 ≤ partialFlux f (π/2) 5) :
    partialFlux f (π/2) 4 < 0 ∧ 0 < partialFlux f (π/2) 5 ∧
      164523280 / 10^13 ≤ shell f 4 (π/2) := by
  have ht : partialFlux f (π/2) 5 = partialFlux f (π/2) 4 + shell f 4 (π/2) :=
    Finset.sum_range_succ _ _
  refine ⟨by linarith, by linarith, by linarith⟩


theorem W_exp (d p : ℝ) (hd : 0 < d) :
    W d p * exp |d*p| ≤ 2*|p| + 1/d := by
  by_cases hp : p = 0
  · rw [hp, W_zero]
    simp
  have ha := abs_pos.mpr hp
  have he : 2*bose (2*d) |p| ≤ 1/d := by
    have hg : 0 < (2*d)*|p| := by positivity
    have hg' := sub_pos.mpr (one_lt_exp_iff.mpr hg)
    rw [bose_at _ _ ha.ne', ← mul_div_assoc, div_le_div_iff₀ hg' hd]
    linarith [add_one_le_exp ((2*d)*|p|)]
  have heven : W d p = W d |p| := by
    rcases le_total 0 p with h|h
    · rw [abs_of_nonneg h]
    rw [abs_of_nonpos h, W_at _ _ hp, W_at _ _ (neg_ne_zero.mpr hp), mul_neg, sinh_neg,
      neg_div_neg_eq]
  rw [heven, abs_mul, abs_of_pos hd]
  have hw := W_sinh d |p| hd
  rw [sinh_eq] at hw
  linarith [thermal_pair d |p| hd]

theorem lower_identity (d p q z Jₗ r v : ℝ) (X Y : ℂ)
    (hd : 0 < d) (hp : p ≠ 0) (den : q*(1-z^2) ≠ 0)
    (gap : v - normSq (X + z • Y) = p*q*(1-z^2*r))
    (current : p*z*Jₗ = exp (-(d*p))*v - exp (d*p)*normSq (X + z • Y)) :
    q*(1-z^2)*Iv d p q z X Y =
      W d p*z*(z*exp (-(d*p))*(q*(1-r)) - Jₗ) := by
  have hs := W_sinh d p hd
  rw [sinh_eq] at hs
  rw [Iv, mul_sub 2, thermal_pair d p hd, mul_sub, mul_left_comm (q*(1-z^2)),
    mul_div_cancel₀ _ den]
  apply mul_left_cancel₀ hp
  linear_combination W d p*current + W d p*exp (-(d*p))*gap -
    2*normSq (X + z • Y)*hs

theorem lower_cancel (c d p q Jₗ r v : ℝ) (X Y : ℂ)
    (hc : 0 < c) (hd : 0 < d) (hp : p ≠ 0) (hq : q ≠ 0)
    (gap : v - normSq (X + exp (-(c*q)) • Y) = p*q*(1-exp (-(c*q))^2*r))
    (current : p*exp (-(c*q))*Jₗ =
      exp (-(d*p))*v - exp (d*p)*normSq (X + exp (-(c*q)) • Y)) :
    Iv d p q (exp (-(c*q))) X Y =
      (W d p*W c q)/(2*q^2)*(exp (-(c*q))*exp (-(d*p))*(q*(1-r)) - Jₗ) := by
  have hn := signed_denominator c q hc hq
  have hs := W_sinh c q hc
  rw [sinh_eq] at hs
  have hq' : (1-exp (-(c*q))^2)*W c q = 2*exp (-(c*q))*q := by
    have hi : exp (c*q)*exp (-(c*q)) = 1 := by rw [← exp_add, add_neg_cancel, exp_zero]
    linear_combination 2*exp (-(c*q))*hs - W c q*hi
  apply mul_left_cancel₀ hn.ne'
  rw [lower_identity _ _ _ _ _ _ _ _ _ hd hp hn.ne' gap current, ← mul_assoc (q*(1-_)), ← mul_div_assoc]
  congr 1
  rw [eq_div_iff (by positivity)]
  linear_combination -q * W d p * hq'

theorem lower_barrier_loss (c d p q Jₗ r v E : ℝ) (X Y : ℂ)
    (hc : 0 < c) (hd : 0 < d) (hp : p ≠ 0) (hq : q ≠ 0)
    (gap : v - normSq (X + exp (-(c*q)) • Y) = p*q*(1-exp (-(c*q))^2*r))
    (current : p*exp (-(c*q))*Jₗ =
      exp (-(d*p))*v - exp (d*p)*normSq (X + exp (-(c*q)) • Y))
    (outgoing : 0 ≤ q*(1-r)) (he : 0 ≤ E)
    (barrier : Jₗ ≤ q^2 * E * exp (|c*q| + |d*p|)) :
    -((2*|p|+1/d)*(2*|q|+1/c))*E/2 ≤ Iv d p q (exp (-(c*q))) X Y := by
  have h1 := W_pos d p hd
  have h2 := W_pos c q hc
  have hm := mul_le_mul (W_exp d p hd) (W_exp c q hc) (by positivity) (by positivity)
  have he' := mul_le_mul_of_nonneg_right hm he
  rw [lower_cancel _ _ _ _ _ _ _ _ _ hc hd hp hq gap current]
  calc
    _ ≤ (W d p*W c q)/(2*q^2)*(-(q^2 * E * exp (|c*q| + |d*p|))) := by
      rw [exp_add]
      have aux : W d p * W c q / (2 * q ^ 2) *
          -(q ^ 2 * E * (exp |c*q| * exp |d*p|)) =
          -(W d p * exp |d*p| * (W c q * exp |c*q|) * E)/2 := by
        field_simp
      rw [aux]
      linarith
    _ ≤ _ := by
      apply mul_le_mul_of_nonneg_left _ (by positivity)
      linarith [mul_nonneg (mul_pos (exp_pos (-(c*q))) (exp_pos (-(d*p)))).le outgoing]

theorem barrier_normalization (D q C K : ℝ)
    (gap : 0 < 1-K) (estimate : D ≤ 4*q^2*C + K*D) :
    D ≤ (4/(1-K))*q^2*C := by
  rw [div_mul_eq_mul_div, div_mul_eq_mul_div, le_div_iff₀ gap]
  linarith


open scoped Matrix

/- The two positively oriented local circuits in the minus/plus bases.
   The final matrix is the adjugate of the change of basis. -/
def monoMatrix (p q x y : ℝ) (A B : ℂ) : Matrix (Fin 2) (Fin 2) ℂ :=
  ((p/q : ℝ) : ℂ) • (
    !![(exp (-y) : ℂ), 0; 0, (exp y : ℂ)] *
    !![A, conj B; B, conj A] *
    !![(exp x : ℂ), 0; 0, (exp (-x) : ℂ)] *
    !![conj A, -conj B; -B, A])

theorem mono_det (p q x y : ℝ) (A B : ℂ) (hq : q ≠ 0)
    (inner_flux : p*(normSq A - normSq B) = q) :
    (monoMatrix p q x y A B).det = 1 := by
  have inv (s : ℝ) : (exp s : ℂ) * (exp (-s) : ℂ) = 1 := by
    rw [← Complex.ofReal_mul, ← exp_add, add_neg_cancel, exp_zero, Complex.ofReal_one]
  rw [monoMatrix, Matrix.det_smul, Matrix.det_mul, Matrix.det_mul, Matrix.det_mul]
  simp [-Complex.ofReal_exp, -Complex.ofReal_div, Matrix.det_fin_two, mul_comm (conj A) A, mul_comm (conj B) B,
    mul_comm (exp (-y) : ℂ) (exp y : ℂ), inv, Complex.mul_conj]
  have hi : ((p/q : ℝ) : ℂ) * ((normSq A : ℂ) - (normSq B : ℂ)) = 1 := by
    norm_cast
    rw [div_mul_eq_mul_div, inner_flux, div_self hq]
  linear_combination (((p/q : ℝ) : ℂ) * ((normSq A : ℂ) - (normSq B : ℂ)) + 1) * hi

theorem mono_trace (p q x y : ℝ) (A B : ℂ) (hq : q ≠ 0)
    (inner_flux : p*(normSq A - normSq B) = q) :
    (monoMatrix p q x y A B).trace.re / 2 =
      cosh x * cosh y - sinh x * sinh y * (p*(normSq A + normSq B)/q) := by
  simp [-Complex.ofReal_exp, monoMatrix, Matrix.trace_fin_two,
    Complex.mul_re, Complex.mul_im, Complex.normSq_apply, cosh_eq, sinh_eq]
  rw [Complex.normSq_apply, Complex.normSq_apply] at inner_flux
  field_simp
  rw [←inner_flux]
  ring

theorem reciprocal_roots (u v : ℂ) (L : ℝ) (prod : u*v = 1)
    (hu : ‖u‖ ≤ exp L) (hv : ‖v‖ ≤ exp L) : (u+v).re / 2 ≤ cosh L := by
  have hp : ‖u‖ * ‖v‖ = 1 := by rw [← norm_mul, prod, norm_one]
  have he : exp L * exp (-L) = 1 := by rw [← exp_add, add_neg_cancel, exp_zero]
  have hm := mul_nonneg (sub_nonneg.mpr hu) (sub_nonneg.mpr hv)
  have hn : ‖u‖ + ‖v‖ ≤ exp L + exp (-L) := by
    apply (mul_le_mul_iff_right₀ (exp_pos L)).mp
    linarith
  rw [Complex.add_re, cosh_eq]
  linarith [Complex.re_le_norm u, Complex.re_le_norm v]

theorem trace_spectral (t : ℂ) (L : ℝ)
    (estimate : ∀ z : ℂ, z^2 - t*z + 1 = 0 → ‖z‖ ≤ exp L) : t.re / 2 ≤ cosh L := by
  obtain ⟨w, hw⟩ := IsAlgClosed.exists_pow_nat_eq (t^2 - 4) (by decide : 0 < (2 : ℕ))
  let u := (t+w)/2
  let v := (t-w)/2
  have hu : u^2 - t*u + 1 = 0 := by unfold u; linear_combination hw/4
  have hv : v^2 - t*v + 1 = 0 := by unfold v; linear_combination hw/4
  have hp : u*v = 1 := by unfold u v; linear_combination -hw/4
  have ha : u+v = t := by unfold u v; ring
  exact ha ▸ reciprocal_roots u v L hp (estimate u hu) (estimate v hv)

theorem monodromy_loss (d p q x L : ℝ) (A B Y : ℂ)
    (hd : 0 < d) (hq : 0 < q) (hp : p ≠ 0) (hx : 0 < x) (hxy : |d*p| ≤ x)
    (inner_flux : p*(normSq A - normSq B) = q)
    (ext : normSq Y ≤ normSq (p • A))
    (estimate : ∀ z : ℂ, z^2 - (monoMatrix p q x (d*p) A B).trace*z +
      (monoMatrix p q x (d*p) A B).det = 0 → ‖z‖ ≤ exp L) :
    -W d p * ((cosh L + 1)/sinh x) ≤ Iv d p q (exp (-x)) (p • conj B) Y := by
  let Je := p*(exp (d*p)*normSq B - exp (-(d*p))*normSq A)
  rw [mono_det _ _ _ _ _ _ hq.ne' inner_flux] at estimate
  have ht := trace_spectral _ _ estimate
  rw [mono_trace _ _ _ _ _ _ hq.ne' inner_flux,
    trace_current _ _ _ _ _ _ Je hq.ne' inner_flux rfl] at ht
  apply trace_bound _ _ _ _ _ _ _ _ _ hd hq hp hx hxy _ ext _ ht
  · rw [Complex.real_smul, Complex.real_smul, Complex.normSq_mul, Complex.normSq_mul,
      Complex.normSq_ofReal, Complex.normSq_conj]
    linear_combination p * inner_flux
  · rw [Complex.real_smul, Complex.real_smul, Complex.normSq_mul, Complex.normSq_mul,
      Complex.normSq_ofReal, Complex.normSq_conj]
    unfold Je
    ring


def energy (F G : ℂ) := normSq F + normSq G
def growth (r : ℝ) (k F G : ℂ) :=
  r*(normSq F - normSq G) + 2*(k*F*conj G).re

theorem growth_square (r : ℝ) (k F G : ℂ) :
    growth r k F G ^ 2 ≤ (r^2 + normSq k) * energy F G ^ 2 := by
  let c := k*F*conj G
  let a := normSq F - normSq G
  have hc : c.re^2 + c.im^2 = normSq k * normSq F * normSq G := by
    rw [← Complex.normSq_conj G, ← Complex.normSq_mul, ← Complex.normSq_mul]
    change c.re^2 + c.im^2 = normSq c
    rw [Complex.normSq_apply, sq, sq]
  have hl : 4*(r^2 + normSq k)*normSq F*normSq G -
      4*r*a*c.re + normSq k*a^2 - 4*c.re^2 ≥ 0 := by
    calc
      _ = normSq (a • k - (2*r) • (conj F*G)) + 4*c.im^2 := by
        rw [Complex.normSq_sub, Complex.real_smul, Complex.real_smul, Complex.normSq_mul,
          Complex.normSq_mul, Complex.normSq_mul, Complex.normSq_ofReal, Complex.normSq_ofReal,
          Complex.normSq_conj, map_mul, map_mul, Complex.conj_ofReal, starRingEnd_self_apply,
          mul_left_comm _ ((2*r : ℝ) : ℂ), Complex.re_ofReal_mul, mul_assoc ((a : ℝ) : ℂ),
          Complex.re_ofReal_mul, ← mul_assoc k]
        linear_combination -4 * hc
      _ ≥ 0 := add_nonneg (Complex.normSq_nonneg _) (by positivity)
  unfold growth energy
  dsimp [a, c] at hl
  linarith

theorem growth_bound (r h : ℝ) (k F G : ℂ) (hh : 0 ≤ h)
    (bound : r^2 + normSq k ≤ h^2) :
    growth r k F G ≤ h * energy F G := by
  have hg := (growth_square r k F G).trans (mul_le_mul_of_nonneg_right bound (sq_nonneg _))
  have he : 0 ≤ energy F G := add_nonneg (Complex.normSq_nonneg _) (Complex.normSq_nonneg _)
  nlinarith [mul_nonneg hh he]


theorem gronwall_arc (a b : ℝ) (E H : ℝ → ℝ)
    (hab : a ≤ b) (he : ContinuousOn E (Icc a b)) (hh : ContinuousOn H (Icc a b))
    (localBound : ∀ t ∈ Ioo a b, ∃ dE dH : ℝ,
      HasDerivAt E dE t ∧ HasDerivAt H dH t ∧ dE ≤ dH * E t) :
    E b ≤ exp (H b - H a) * E a := by
  let u := fun t => exp (-H t) * E t
  have derivBound : ∀ t ∈ interior (Icc a b), ∃ x : ℝ, HasDerivAt u x t ∧ x ≤ 0 := by
    rw [interior_Icc]
    intro t ht
    obtain ⟨de, dh, h1, h2, hb⟩ := localBound t ht
    refine ⟨_, h2.neg.exp.mul h1, ?_⟩
    simp only [Pi.neg_apply]
    linarith [mul_le_mul_of_nonneg_left hb (exp_pos (-H t)).le]
  have hu : AntitoneOn u (Icc a b) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc a b) ((continuous_exp.comp_continuousOn hh.neg).mul he)
    · intro t ht
      obtain ⟨x, h1, _⟩ := derivBound t ht
      exact h1.differentiableAt.differentiableWithinAt
    · intro t ht
      obtain ⟨x, h1, h2⟩ := derivBound t ht
      change deriv u t ≤ 0
      rw [h1.deriv]
      exact h2
  have hv := hu (left_mem_Icc.mpr hab) (right_mem_Icc.mpr hab) hab
  dsimp [u] at hv
  rw [exp_neg, inv_mul_le_iff₀ (exp_pos _)] at hv
  rwa [sub_eq_add_neg, exp_add, mul_assoc]

theorem eigen_growth (z : ℂ) (L e0 e1 : ℝ) (he : 0 < e0)
    (periodic : e1 = ‖z‖^2 * e0) (cost : e1 ≤ exp (2*L)*e0) : ‖z‖ ≤ exp L := by
  rw [periodic, exp_two_mul] at cost
  have hg := (mul_le_mul_iff_left₀ he).mp cost
  nlinarith [exp_pos L]


def lossMode (f : Modes) : Modes := fun l m t w => max (-f l m t w) 0

theorem loss_dom (f : Modes) (g : Envelope) (h : Dom f g) : Dom (lossMode f) g := by
  refine ⟨?_, ?_, h.integ, ?_, h.finite⟩
  · intro l m hm t ht
    exact (mode_integrable _ _ h _ _ hm _ ht).neg_part.aestronglyMeasurable
  · intro l m hm t ht
    filter_upwards [h.major l m hm t ht] with w hw
    rw [lossMode, Real.norm_eq_abs, abs_of_nonneg (le_max_right _ _)]
    rw [Real.norm_eq_abs] at hw
    exact max_le ((neg_le_abs _).trans hw) ((abs_nonneg _).trans hw)
  · intro l m hm
    filter_upwards [h.cont l m hm] with w hw
    exact hw.neg.sup continuousOn_const

theorem loss_subset (f : Modes) (g : Envelope) (h : Dom f g)
    (t : ℝ) (ht : t ∈ band) (A B : Window) (sub : ∀ l m, A l m ⊆ B l m)
    (k n : ℕ) :
    -block f t A k n ≤ block (lossMode f) t B k n := by
  rw [block, ← Finset.sum_neg_distrib]
  apply Finset.sum_le_sum
  intro j _
  rw [← Finset.sum_neg_distrib]
  apply Finset.sum_le_sum
  intro m hm
  let l := k+j
  have hi := mode_integrable f g h l m hm t ht
  rw [← integral_neg]
  refine (integral_mono hi.neg.integrableOn hi.neg_part.integrableOn
    (fun w => le_max_left _ _)).trans ?_
  exact setIntegral_mono_set hi.neg_part.integrableOn
    (ae_of_all _ (fun w => le_max_right _ _)) (ae_of_all _ (fun _ hw => sub l m hw))

theorem end_loss (f : Modes) (g : Envelope) (h : Dom f g)
    (t : ℝ) (ht : t ∈ band) (n : ℕ) :
    -infiniteEnd f t n ≤ infiniteEnd (lossMode f) t n := by
  have su (F : Modes) (dom : Dom F g) : Summable (fun j => shell F (j+n) t) :=
    (summable_nat_add_iff (f := fun l => shell F l t) n).mpr
      (show Summable (fun l => shell F l t) from
        h.finite.of_norm_bounded (fun l => shell_le F g dom l t ht))
  rw [infiniteEnd, ← tsum_neg]
  apply (su f h).neg.tsum_le_tsum _ (su _ (loss_dom f g h))
  intro j
  change -shell f (j+n) t ≤ shell (lossMode f) (j+n) t
  rw [shell, ← Finset.sum_neg_distrib]
  apply Finset.sum_le_sum
  intro m hm
  have hi := mode_integrable f g h _ _ hm _ ht
  rw [← integral_neg]
  exact integral_mono hi.neg hi.neg_part (fun w => le_max_left _ _)

theorem end_nonneg (f : Modes) (t : ℝ) (n : ℕ) :
    0 ≤ infiniteEnd (lossMode f) t n := by
  exact tsum_nonneg fun _ => Finset.sum_nonneg fun _ _ =>
    integral_nonneg (fun _ => le_max_right _ _)


def surface : Spin → ℝ
  | .a90 => π/3
  | .a95 => π/4
  | .a99 => π/6

def lastSector : Spin → ℕ
  | .a90 => 30
  | .a95 => 20
  | .a99 => 10

def selected (s : Spin) (l : ℕ) (m : ℤ) : Prop :=
  (6 ≤ l ∧ l ≤ 10 ∧ (Even (l + m.natAbs) ∨ m = (l : ℤ) - 1)) ∨
  (11 ≤ l ∧ l ≤ lastSector s ∧ m = (l : ℤ))

def clipped (s : Spin) : Window := fun l m =>
  let d := Real.sqrt (1 - spin s ^ 2)
  let α := 2*π*(1-d)/d
  let Ω := spin s/(2*(1-d))
  Ioi (4/1000) ∩ {w : ℝ | |w - m*Ω| < (40 + 6*log (l + 1/2 : ℝ))/(2*α)}

def chosen (s : Spin) : Window := by
  classical
  exact fun l m => if selected s l m then clipped s l m else ∅

theorem chosen_meas (s : Spin) (l : ℕ) (m : ℤ) :
    MeasurableSet (chosen s l m) := by
  unfold chosen
  split
  · exact measurableSet_Ioi.inter (measurableSet_lt
      ((measurable_id.sub measurable_const).abs) measurable_const)
  · exact MeasurableSet.empty

def panels (s : Spin) (f : Modes) (t : ℝ) :=
  block f t (chosen s) 6 count

def charged (s : Spin) (f : Modes) (t : ℝ) :=
  block (lossMode f) t (fun l m => (chosen s l m)ᶜ) 6 count +
    infiniteEnd (lossMode f) t (10^17)

def EquatorParity (f : Modes) :=
  ∀ l, ∀ m ∈ ms l, ¬Even (l + m.natAbs) → ∀ w, f l m (π/2) w = 0

theorem chosen_parity (s : Spin) (f : Modes) (hp : EquatorParity f) :
    block f (π/2) (fun l m => targetWindow s l m ∩ chosen s l m) 6 count =
      panels s f (π/2) := by
  simp only [panels, block]
  apply Finset.sum_congr rfl
  intro j _
  apply Finset.sum_congr rfl
  intro m hm
  by_cases h : Even (6+j + m.natAbs)
  · have eq : targetWindow s (6+j) m = clipped s (6+j) m := by
      unfold targetWindow narrow
      simp [clipped, h]
    rw [eq]
    by_cases hsel : selected s (6+j) m
    · simp [chosen, hsel]
    · simp [chosen, hsel]
  · simp [hp _ _ hm h]

theorem narrow_charged (s : Spin) (f : Modes) (g : Envelope) (h : Dom f g)
    (hp : EquatorParity f) :
    panels s f (π/2) - charged s f (π/2) ≤ RB s f := by
  have ht : π/2 ∈ band := ⟨by positivity, le_rfl⟩
  rw [RB, block_select _ _ h _ ht _ _ (targetWindow s) (chosen s)
    (narrow_meas _ _) (chosen_meas s), chosen_parity s f hp, charged]
  have hs := loss_subset f g h _ ht (fun l m => targetWindow s l m \ chosen s l m)
    (fun l m => (chosen s l m)ᶜ) (fun _ _ _ hw => hw.2) 6 count
  linarith only [hs, end_nonneg f (π/2) (10^17)]

theorem full_charged (s : Spin) (f : Modes) (g : Envelope) (h : Dom f g)
    (t : ℝ) (ht : t ∈ band) :
    partialFlux f t 6 + panels s f t - charged s f t ≤ total f t := by
  have hs := degree_split f g h _ ht 6 count (chosen s) (chosen_meas s)
  rw [coverage] at hs
  have hb := loss_subset f g h _ ht (fun l m => (chosen s l m)ᶜ)
    (fun l m => (chosen s l m)ᶜ) (fun _ _ => Subset.rfl) 6 count
  rw [hs, panels, charged]
  linarith only [hb, end_loss f g h _ ht (10^17)]

theorem sample_band (s : Spin) : surface s ∈ band ∧ 0 < surface s ∧ surface s < π/2 := by
  cases s <;> simp only [surface, band, mem_Icc] <;> constructor <;> constructor <;>
    linarith [Real.pi_pos]

def initialSample : Spin → ℝ
  | .a90 => -30696838/10^13
  | .a95 => 21603463/10^13
  | .a99 => 8432618/10^13

def sampleCost : Spin → ℝ
  | .a90 => 2500/10^9
  | .a95 => 320/10^9
  | .a99 => 160/10^9

def equatorCost : Spin → ℝ
  | .a90 => 420/10^9
  | .a95 => 120/10^9
  | .a99 => 54/10^9


theorem selected_degree (s : Spin) (l : ℕ) (m : ℤ) (sel : selected s l m) :
    6 ≤ l ∧ l ≤ lastSector s := by
  have hk : 10 ≤ lastSector s := by cases s <;> decide
  unfold selected at sel
  rcases sel with ⟨hl,hu,_⟩|⟨hl,hu,_⟩ <;> omega

theorem finite_panels (s : Spin) (f : Modes) (t : ℝ) :
    panels s f t = block f t (chosen s) 6 (lastSector s - 5) := by
  have hk : lastSector s ≤ 30 := by cases s <;> decide
  have hcount : 30 ≤ count := by norm_num [count]
  simp only [panels, block]
  refine (Finset.sum_subset (Finset.range_mono (by omega)) ?_).symm
  intro j _ hj
  rw [Finset.mem_range, not_lt] at hj
  apply Finset.sum_eq_zero
  intro m _
  have hn : ¬ selected s (6+j) m := by
    intro hsel
    have := (selected_degree _ _ _ hsel).2
    omega
  simp [chosen, hn]

def integerTotal (s : Spin) (v : ℕ → ℤ → ℤ) :=
  ∑ j ∈ Finset.range (lastSector s - 5), ∑ m ∈ ms (6+j), v (6+j) m

def PanelInput (s : Spin) (f : Modes) (t : ℝ) (v : ℕ → ℤ → ℤ) :=
  ∀ l, 6 ≤ l → l ≤ lastSector s → ∀ m ∈ ms l,
    (v l m : ℝ)/10^23 ≤ ∫ w in chosen s l m, f l m t w ∂freq

theorem panel_reduce (s : Spin) (f : Modes) (t : ℝ) (v : ℕ → ℤ → ℤ)
    (hv : PanelInput s f t v) :
    (integerTotal s v : ℝ)/10^23 ≤ panels s f t := by
  rw [finite_panels, integerTotal]
  push_cast
  simp only [Finset.sum_div]
  apply block_lower f t 6 (lastSector s - 5) (chosen s) (fun l m => (v l m : ℝ)/10^23)
  intro l hl hu m hm
  have hk : 10 ≤ lastSector s := by cases s <;> decide
  exact hv l hl (by omega) m hm


structure Inputs (s : Spin) (f : Modes) (g : Envelope) (e t : ℕ → ℤ → ℤ) : Prop where
  dom : Dom f g
  parity : EquatorParity f
  pole : total f 0 ≤ upperPole s
  lowE : lowEquator s ≤ partialFlux f (π/2) 6
  lowT : initialSample s ≤ partialFlux f (surface s) 6
  rowsE : PanelInput s f (π/2) e
  rowsT : PanelInput s f (surface s) t
  capE : charged s f (π/2) ≤ equatorCost s
  capT : charged s f (surface s) ≤ sampleCost s

def Conclusion (s : Spin) (f : Modes) :=
  -tolerance s < RB s f ∧ Opposite f ∧ 0 < total f (surface s) ∧
  ∃ t ∈ Ioo (0 : ℝ) (surface s), total f t = 0

theorem all_degrees (s : Spin) (f : Modes) (g : Envelope) (e t : ℕ → ℤ → ℤ)
    (h : Inputs s f g e t)
    (rhsE : -tolerance s < (integerTotal s e : ℝ)/10^23 - equatorCost s)
    (rhsT : 0 < initialSample s + (integerTotal s t : ℝ)/10^23 - sampleCost s) :
    Conclusion s f := by
  have he := panel_reduce _ _ _ _ h.rowsE
  have ht := panel_reduce _ _ _ _ h.rowsT
  have ha : π/2 ∈ band := ⟨by positivity, le_rfl⟩
  have hb := sample_band s
  have hn := h.pole.trans_lt (margin s).1
  have hr : -tolerance s < RB s f := by
    linarith only [rhsE, he, h.capE, narrow_charged s f g h.dom h.parity]
  have hp : 0 < total f (π/2) := by
    linarith only [rhsE, he, h.capE, h.lowE, (margin s).2, full_charged s f g h.dom _ ha]
  have hs : 0 < total f (surface s) := by
    linarith only [rhsT, ht, h.capT, h.lowT, full_charged s f g h.dom _ hb.1]
  exact ⟨hr, ⟨hn, hp, angular_crossing f g h.dom _ _ le_rfl ha.1 le_rfl hn hp⟩,
    hs, angular_crossing f g h.dom _ _ le_rfl hb.1.1 hb.1.2 hn hs⟩

end FluxCore
