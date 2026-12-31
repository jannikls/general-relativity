import Mathlib

namespace Bridge
open Filter Topology

-- change resolvent|2*q/3 < C|q < C
theorem resolvent (q C : ℝ) (hq : 2 ≤ q)
    (h : (4*q)^2 ≤ C * (16*q+8)) : 2*q/3 < C := by
  by_contra! h'
  have k := mul_le_mul_of_nonneg_right h' (show 0 ≤ 16*q+8 by linarith)
  nlinarith [mul_nonneg (show 0 ≤ q by linarith) (show 0 ≤ q-2 by linarith)]

-- change finiteEnergy|≤ cap * energy|< cap * energy
theorem finiteEnergy {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℝ E]
    (x y : E) (cap energy : ℝ) (hx : ‖x‖^2 ≤ cap) (hy : ‖y‖^2 ≤ energy) :
    (inner ℝ x y)^2 ≤ cap * energy := by
  have c : ‖inner ℝ x y‖ ≤ ‖x‖ * ‖y‖ := norm_inner_le_norm x y
  rw [Real.norm_eq_abs] at c
  calc
    _ = |inner ℝ x y|^2 := (sq_abs _).symm
    _ ≤ (‖x‖*‖y‖)^2 := by gcongr
    _ = ‖x‖^2 * ‖y‖^2 := mul_pow _ _ _
    _ ≤ _ := mul_le_mul hx hy (sq_nonneg _) ((sq_nonneg _).trans hx)

-- change tailPower|1 < a / c|2 < a / c
theorem tailPower (c a : ℝ) (hc : 0 < c) (h : c < a) :
    1 < a / c := by
  exact (one_lt_div hc).mpr h

-- change noMatch|a = r*x|a = 2*r*x
theorem noMatch (a b x y r : ℝ) (h : b*x < a*y) :
    ¬ (b = r*y ∧ a = r*x) := by
  rintro ⟨hb,ha⟩
  rw [hb,ha] at h
  linarith

-- change variationLimit|Tendsto d atTop (𝓝 1)|Tendsto d atTop (𝓝 2)
theorem variationLimit (p q d : ℕ → ℝ)
    (hp : Tendsto p atTop (𝓝 1)) (hq : Tendsto q atTop (𝓝 0))
    (h : ∀ i, p i - q i ≤ d i) (hd : ∀ i, d i ≤ 1) :
    Tendsto d atTop (𝓝 1) := by
  have h1 := hp.sub hq
  rw [sub_zero] at h1
  exact tendsto_of_tendsto_of_tendsto_of_le_of_le h1 tendsto_const_nhds h hd

-- change vacuumShift|m - e ≤|m ≤
theorem vacuumShift (m e f v : ℝ) (hf : m ≤ f) (hv : 0 ≤ v) :
    m - e ≤ f + v - e := by
  linarith

-- change repulsion|u^2 / 3|u^2 / 4
theorem repulsion (u c s : ℝ) (hs : 0 < s)
    (h : 3*(u*c - s) ≤ u^2*s) :
    u*c/s - 1 ≤ u^2 / 3 := by
  rw [sub_le_iff_le_add,div_le_iff₀ hs]
  linarith

-- change singletLower|4*k*u ≤ gap|5*k*u ≤ gap
theorem singletLower (gap k u norm hess drift : ℝ)
    (hn : 0 < norm) (hk : 0 < k)
    (hb : gap * norm = k * (hess + drift))
    (hp : 2*u*norm ≤ hess) (hc : 2*u*norm ≤ drift) :
    4*k*u ≤ gap := by
  apply le_of_mul_le_mul_right _ hn
  nlinarith [mul_le_mul_of_nonneg_left (add_le_add hp hc) hk.le]

-- change singletUpper|≤ 4*k*w|≤ 3*k*w
theorem singletUpper (k w dim r var score : ℝ)
    (hk : 0 < k) (hr : 0 < r) (hv : 0 < var)
    (hd : dim ≤ 2*w*r) (hs : score ≤ dim + 2*w*r)
    (hc : (2*r)^2 ≤ var * score) :
    4*k*r / var ≤ 4*k*w := by
  have h : r ≤ w*var := by
    apply le_of_mul_le_mul_right _ hr
    nlinarith [mul_le_mul_of_nonneg_left (show score ≤ 4*w*r by linarith) hv.le]
  rw [div_le_iff₀ hv]
  nlinarith [mul_le_mul_of_nonneg_left h hk.le]

-- change radialUnits|16*k^2*u2|8*k^2*u2
theorem radialUnits (k a n p u2 : ℝ) (hk : k ≠ 0) (ha : a ≠ 0)
    (h : u2 = a^2 + (p/(2*k))^2 - a*n/6) :
    16*k^2*u2 = 4*((2*k*a)^2*(1-n/(6*a))+p^2) := by
  rw [h]
  field_simp
  ring

-- change twoBlocks|2*z*s*t|3*z*s*t
theorem twoBlocks (x y z l s t : ℝ) (h : x < l)
    (hc : z^2 ≤ (l-x)*(l-y)) :
    x*s^2 + 2*z*s*t + y*t^2 ≤ l*(s^2+t^2) := by
  apply le_of_mul_le_mul_left _ (sub_pos.mpr h)
  nlinarith only [sq_nonneg ((l-x)*s-z*t),mul_le_mul_of_nonneg_right hc (sq_nonneg t)]

-- change stepIterate|2*c*((2:ℝ)^n-1)|c*((2:ℝ)^n-1)
theorem stepIterate (b : ℕ → ℝ) (c : ℝ) (h : ∀ i, b (i+1) ≤ b i/2+c) (n : ℕ) :
    (2:ℝ)^n * b n ≤ b 0 + 2*c*((2:ℝ)^n-1) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ]
    nlinarith only [ih,mul_le_mul_of_nonneg_left (h n) (show 0 ≤ (2:ℝ)^n by positivity)]

-- change physicalGap|B*m / 12|B*m / 6
theorem physicalGap (q B m b : ℝ) (hq : 0 < q) (hm : 0 < m)
    (h : q*B/2 < b) : B*m / 12 < b*m/(6*q) := by
  rw [lt_div_iff₀ (by positivity : 0 < 6*q)]
  nlinarith [mul_lt_mul_of_pos_right h hm]

-- change amplifiedCost|good i) ≤ M * prob|good i) ≤ M * prob / 2
theorem amplifiedCost {ι : Type*} (s : Finset ι) (good hit : ι → ℝ)
    (M cost prob : ℝ) (h : ∀ i ∈ s, Real.exp (-cost) * good i ≤ hit i)
    (hm : ∑ i ∈ s, hit i ≤ M * prob) :
    Real.exp (-cost) * (∑ i ∈ s, good i) ≤ M * prob := by
  rw [Finset.mul_sum]
  exact (Finset.sum_le_sum h).trans hm

-- change conditionalPacking|Real.exp (-p * n)|Real.exp (-2*p * n)
theorem conditionalPacking {ι : Type*} (s : Finset ι) (success : ι → ℝ) (p n : ℝ)
    (h : ∀ i ∈ s, success i ≤ 1) (hm : p*n ≤ ∑ i ∈ s, success i) :
    (∏ i ∈ s, (1-success i)) ≤ Real.exp (-p * n) := by
  calc
    _ ≤ ∏ i ∈ s, Real.exp (-success i) := by
      apply Finset.prod_le_prod₀
      · intro i hi
        linarith [h i hi]
      · intro i _
        linarith [Real.add_one_le_exp (-success i)]
    _ = Real.exp (-(∑ i ∈ s, success i)) := by
      rw [← Finset.sum_neg_distrib,Real.exp_sum]
    _ ≤ _ := by
      apply Real.exp_le_exp.mpr
      linarith

-- change conditionalAverage|bad + δ|bad / 2 + δ
theorem conditionalAverage {ι : Type*} (s : Finset ι) (weight miss exceptional : ι → ℝ)
    (bad δ : ℝ) (hw : ∀ i ∈ s, 0 ≤ weight i) (hn : ∑ i ∈ s, weight i = 1)
    (hb : ∑ i ∈ s, weight i * exceptional i ≤ bad)
    (h : ∀ i ∈ s, miss i ≤ exceptional i + δ) :
    (∑ i ∈ s, weight i * miss i) ≤ bad + δ := by
  calc
    _ ≤ ∑ i ∈ s, weight i * (exceptional i + δ) := by
      exact Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (h i hi) (hw i hi)
    _ ≤ _ := by
      simp only [mul_add, Finset.sum_add_distrib, ← Finset.sum_mul,hn,one_mul]
      exact add_le_add_left hb _

-- change geometricMismatch|∃ r, C (q*r) ≠ a*C r|∃ r, C (q*r) > a*C r
theorem geometricMismatch (C : ℕ → ℝ) (q : ℕ) (a : ℝ)
    (h : ∃ n : ℕ, C (q^n) < a^n * C 1) :
    ∃ r, C (q*r) ≠ a*C r := by
  by_contra! h'
  have step (n : ℕ) : C (q^n) = a^n*C 1 := by
    induction n with
    | zero => simp
    | succ n ih =>
      rw [pow_succ',pow_succ',h',ih]
      ring
  obtain ⟨n,hn⟩ := h
  exact (ne_of_lt hn) (step n)

end Bridge
