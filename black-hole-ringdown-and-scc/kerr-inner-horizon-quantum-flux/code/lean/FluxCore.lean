module
public import Mathlib

@[expose] public section
open Real MeasureTheory Set Filter Topology
open Complex (normSq)
open scoped ComplexConjugate
noncomputable section
namespace FluxCore

/- The signed event frequency k can be negative. Use U=p A, X=p conj(B),
   Y=ρ U with p the inner frequency. -/

theorem vacuum_cancel (k p z h : ℝ) (U X Y : ℂ)
    (current : normSq U - normSq X = k * p) (hk : k ≠ 0)
    (hz : 1 - z^2 ≠ 0) (hh : 1 - h^2 ≠ 0) :
    (normSq U - normSq Y) / k +
      ((1+z^2) * (normSq X + normSq Y) + 4*z*(X * conj Y).re) / (k*(1-z^2)) -
      p * (1+h^2)/(1-h^2) =
    2 * (normSq (X + z • Y) / (k*(1-z^2)) - p*h^2/(1-h^2)) := by
  rw [Complex.normSq_add, Complex.real_smul, Complex.normSq_mul,
      Complex.normSq_ofReal, map_mul, Complex.conj_ofReal, mul_left_comm X,
      Complex.re_ofReal_mul]
  rw [show normSq U = k*p + normSq X by linarith]
  field_simp
  ring

def sh (c : ℝ) := dslope (fun x : ℝ => sinh (c*x)) 0

theorem sh_zero (c : ℝ) : sh c 0 = c := by
  rw [sh, dslope_same]
  simpa using (((hasDerivAt_id' (0 : ℝ)).const_mul c).sinh.deriv)

theorem sh_at (c k : ℝ) (hk : k ≠ 0) : sh c k = sinh (c*k)/k := by
  simp [sh, dslope_of_ne _ hk, slope_def_field]

theorem sh_cont (c : ℝ) : Continuous (sh c) := by
  rw [continuous_iff_continuousAt]
  intro k
  by_cases hk : k = 0
  · subst k
    exact continuousAt_dslope_same.mpr
      (((hasDerivAt_id' (0 : ℝ)).const_mul c).sinh.differentiableAt)
  · apply (continuousAt_dslope_of_ne hk).mpr
    fun_prop

theorem sh_ne (c k : ℝ) (hc : c ≠ 0) : sh c k ≠ 0 := by
  by_cases hk : k = 0
  · simpa [hk, sh_zero] using hc
  rw [sh_at c k hk]
  exact div_ne_zero (sinh_ne_zero.mpr (mul_ne_zero hc hk)) hk

def inner (c p : ℝ) := cosh (c*p) / sh c p

theorem inner_at (c p : ℝ) (hp : p ≠ 0) :
    inner c p = p * cosh (c*p) / sinh (c*p) := by
  rw [inner, sh_at c p hp, div_div_eq_mul_div, mul_comm]

theorem inner_zero (c : ℝ) : inner c 0 = 1/c := by
  simp [inner, sh_zero]

theorem inner_cont (c : ℝ) (hc : c ≠ 0) : Continuous (inner c) := by
  exact Continuous.div (by fun_prop) (sh_cont c) (fun p => sh_ne c p hc)

def event (c : ℝ) (X Y : ℝ → ℂ) (k : ℝ) :=
  normSq (dslope (X + Y) 0 k) / sh c k +
    sh c k / (cosh (c*k)+1) * (normSq (X k) + normSq (Y k))

theorem event_at (c k : ℝ) (X Y : ℝ → ℂ) (hc : c ≠ 0) (hk : k ≠ 0)
    (cancel : X 0 + Y 0 = 0) :
    event c X Y k =
      (cosh (c*k) * (normSq (X k) + normSq (Y k)) + 2 * (X k * conj (Y k)).re) /
        (k * sinh (c*k)) := by
  have hs := sinh_ne_zero.mpr (mul_ne_zero hc hk)
  have ht : cosh (c*k) + 1 ≠ 0 := by linarith [cosh_pos (c*k)]
  rw [event, sh_at c k hk, dslope_of_ne _ hk, slope_def_module, Pi.add_apply,
      Pi.add_apply, cancel, sub_zero, sub_zero, Complex.real_smul, Complex.normSq_mul,
      Complex.normSq_ofReal, Complex.normSq_add]
  field_simp
  linear_combination -(normSq (X k) + normSq (Y k)) * cosh_sq_sub_sinh_sq (k*c)

theorem event_zero (c : ℝ) (X Y : ℝ → ℂ) (cancel : X 0 + Y 0 = 0) :
    event c X Y 0 = normSq (deriv (X+Y) 0) / c + c * normSq (X 0) := by
  have he : Y 0 = -X 0 := eq_neg_of_add_eq_zero_right cancel
  rw [event, dslope_same, sh_zero, mul_zero, cosh_zero, he, Complex.normSq_neg]
  ring

theorem event_cont (c : ℝ) (X Y : ℝ → ℂ) (hc : c ≠ 0)
    (hx : DifferentiableAt ℝ X 0) (hy : DifferentiableAt ℝ Y 0) :
    ContinuousAt (event c X Y) 0 := by
  have he : ContinuousAt (dslope (X+Y) 0) 0 := continuousAt_dslope_same.mpr (hx.add hy)
  have hb : ContinuousAt (fun k : ℝ => cosh (c*k) + 1) 0 := by fun_prop
  exact ((Complex.continuous_normSq.continuousAt.comp he).div
    (sh_cont c).continuousAt (sh_ne c 0 hc)).add
    (((sh_cont c).continuousAt.div hb (by simp)).mul
      ((Complex.continuous_normSq.continuousAt.comp hx.continuousAt).add
      (Complex.continuous_normSq.continuousAt.comp hy.continuousAt)))

theorem threshold_cancel (D Q U X : ℂ) (hd : D ≠ 0) (hq : Q = D) (hx : X = U) :
    X + (-Q / D) * U = 0 := by
  simp [hq, hx, hd]

theorem infinity_at (k w : ℝ) (D U : ℂ) (hk : k ≠ 0) :
    w / k^2 * normSq ((2 * Complex.I * k / D) * U) =
      4*w * normSq U / normSq D := by
  rw [Complex.normSq_mul, map_div₀, Complex.normSq_mul, Complex.normSq_ofReal,
    Complex.normSq_mul, Complex.normSq_I]
  norm_num
  by_cases h : normSq D = 0
  · simp [h]
  field_simp

def raw (c d : ℝ) (S w p : ℝ → ℝ) (D U X Y : ℝ → ℂ) (k : ℝ) :=
  S k ^ 2 * (w k / k^2 * normSq ((2 * Complex.I * k / D k) * U k) +
    (cosh (c*k) * (normSq (X k) + normSq (Y k)) + 2 * (X k * conj (Y k)).re) /
      (k * sinh (c*k)) - p k * cosh (d*p k) / sinh (d*p k))

def reg (c d : ℝ) (S w p : ℝ → ℝ) (D U X Y : ℝ → ℂ) (k : ℝ) :=
  S k ^ 2 * (4*w k * normSq (U k) / normSq (D k) + event c X Y k - inner d (p k))

theorem reg_cont (c d : ℝ) (S w p : ℝ → ℝ) (D U X Y : ℝ → ℂ)
    (hc : c ≠ 0) (hd : d ≠ 0) (hn : D 0 ≠ 0)
    (hs : ContinuousAt S 0) (hw : ContinuousAt w 0) (hp : ContinuousAt p 0)
    (hD : ContinuousAt D 0) (hu : ContinuousAt U 0)
    (hx : DifferentiableAt ℝ X 0) (hy : DifferentiableAt ℝ Y 0) :
    ContinuousAt (reg c d S w p D U X Y) 0 := by
  have he : normSq (D 0) ≠ 0 := by simpa using hn
  exact (hs.pow 2).mul (((((continuousAt_const.mul hw).mul
     (Complex.continuous_normSq.continuousAt.comp hu)).div
     (Complex.continuous_normSq.continuousAt.comp hD) he).add
     (event_cont c X Y hc hx hy)).sub ((inner_cont d hd).continuousAt.comp hp))

theorem threshold_limit (c d : ℝ) (S w p : ℝ → ℝ) (D U X Y : ℝ → ℂ)
    (hc : c ≠ 0) (hd : d ≠ 0) (hn : D 0 ≠ 0) (hp0 : p 0 ≠ 0)
    (hs : ContinuousAt S 0) (hw : ContinuousAt w 0) (hp : ContinuousAt p 0)
    (hD : ContinuousAt D 0) (hu : ContinuousAt U 0)
    (hx : DifferentiableAt ℝ X 0) (hy : DifferentiableAt ℝ Y 0)
    (cancel : X 0 + Y 0 = 0) :
    Tendsto (raw c d S w p D U X Y) (𝓝[≠] 0) (𝓝 (reg c d S w p D U X Y 0)) := by
  apply ((reg_cont c d S w p D U X Y hc hd hn hs hw hp hD hu hx hy).tendsto.mono_left
    nhdsWithin_le_nhds).congr'
  have he : ∀ᶠ k in 𝓝[≠] (0 : ℝ), p k ≠ 0 :=
    (hp.eventually_ne hp0).filter_mono nhdsWithin_le_nhds
  filter_upwards [self_mem_nhdsWithin, he] with k hk hpk
  change k ≠ 0 at hk
  rw [reg, raw, event_at c k X Y hc hk cancel, inner_at d (p k) hpk,
      infinity_at k (w k) (D k) (U k) hk]

/- A shell includes all m. The envelopes must control the absolute values
   after the pointwise thermal subtraction. -/

abbrev Modes := ℕ → ℤ → ℝ → ℝ → ℝ
abbrev Envelope := ℕ → ℤ → ℝ → ℝ
def band := Icc (0 : ℝ) (π/2)
def freq := volume.restrict (Ioi (0 : ℝ))
def ms (l : ℕ) := Finset.Icc (-(l : ℤ)) (l : ℤ)
def shell (f : Modes) (l : ℕ) (t : ℝ) :=
  ∑ m ∈ ms l, ∫ w, f l m t w ∂freq
def total (f : Modes) (t : ℝ) := ∑' l, shell f l t
def cost (g : Envelope) (l : ℕ) := ∑ m ∈ ms l, ∫ w, g l m w ∂freq

structure Dom (f : Modes) (g : Envelope) : Prop where
  meas : ∀ l, ∀ m ∈ ms l, ∀ t ∈ band, AEStronglyMeasurable (f l m t) freq
  major : ∀ l, ∀ m ∈ ms l, ∀ t ∈ band, ∀ᵐ w ∂freq, ‖f l m t w‖ ≤ g l m w
  integ : ∀ l, ∀ m ∈ ms l, Integrable (g l m) freq
  cont : ∀ l, ∀ m ∈ ms l, ∀ᵐ w ∂freq, ContinuousOn (fun t => f l m t w) band
  finite : Summable (cost g)

theorem mode_integrable (f : Modes) (g : Envelope) (h : Dom f g) (l : ℕ)
    (m : ℤ) (hm : m ∈ ms l) (t : ℝ) (ht : t ∈ band) : Integrable (f l m t) freq := by
  exact (h.integ l m hm).mono' (h.meas l m hm t ht) (h.major l m hm t ht)

theorem absolute (f : Modes) (g : Envelope) (h : Dom f g) (t : ℝ) (ht : t ∈ band) :
    Summable (fun l => ∑ m ∈ ms l, ∫ w, ‖f l m t w‖ ∂freq) := by
  apply h.finite.of_norm_bounded
  intro l
  rw [Real.norm_eq_abs, abs_of_nonneg (by positivity)]
  exact Finset.sum_le_sum (fun m hm => integral_mono_ae
    (mode_integrable f g h l m hm t ht).norm (h.integ l m hm) (h.major l m hm t ht))

theorem shell_le (f : Modes) (g : Envelope) (h : Dom f g) (l : ℕ)
    (t : ℝ) (ht : t ∈ band) : ‖shell f l t‖ ≤ cost g l := by
  apply (norm_sum_le _ _).trans
  exact Finset.sum_le_sum (fun m hm =>
    (norm_integral_le_integral_norm _).trans (integral_mono_ae
      (mode_integrable f g h l m hm t ht).norm (h.integ l m hm) (h.major l m hm t ht)))

theorem uniform (f : Modes) (g : Envelope) (h : Dom f g) :
    TendstoUniformlyOn (fun N t => ∑ l ∈ Finset.range N, shell f l t)
      (total f) atTop band := by
  exact tendstoUniformlyOn_tsum_nat h.finite (shell_le f g h)

theorem all_cont (f : Modes) (g : Envelope) (h : Dom f g) : ContinuousOn (total f) band := by
  apply continuousOn_tsum _ h.finite (shell_le f g h)
  intro l
  exact continuousOn_finsetSum (ms l) (fun m hm =>
    continuousOn_of_dominated (h.meas l m hm) (h.major l m hm) (h.integ l m hm) (h.cont l m hm))

theorem truncation (f : Modes) (g : Envelope) (h : Dom f g) (t : ℝ) (ht : t ∈ band)
    (N : ℕ) : |total f t - ∑ l ∈ Finset.range N, shell f l t| ≤ ∑' j, cost g (j+N) := by
  have hf : Summable (fun l => shell f l t) :=
    h.finite.of_norm_bounded (fun l => shell_le f g h l t ht)
  rw [total, ← hf.sum_add_tsum_nat_add N, add_sub_cancel_left, ← Real.norm_eq_abs]
  exact ((summable_nat_add_iff N).mpr hf).hasSum.norm_le_of_bounded
    ((summable_nat_add_iff N).mpr h.finite).hasSum (fun j => shell_le f g h (j+N) t ht)

theorem geometric (f : Modes) (g : Envelope) (h : Dom f g) (t : ℝ) (ht : t ∈ band)
    (N : ℕ) (C q : ℝ) (hq : 0 ≤ q) (hq' : q < 1)
    (hC : ∀ j : ℕ, cost g (j+N) ≤ C*q^j) :
    |total f t - ∑ l ∈ Finset.range N, shell f l t| ≤ C/(1-q) := by
  apply (truncation f g h t ht N).trans
  have he := (hasSum_geometric_of_lt_one hq hq').mul_left C
  rw [div_eq_mul_inv, ← he.tsum_eq]
  exact ((summable_nat_add_iff N).mpr h.finite).tsum_le_tsum hC he.summable

/- S is real and the value at the fixed point is unchanged by the real
   part of every azimuthal rotation character. -/
def weighted (S : Modes) (K : Envelope) : Modes := fun l m t w => S l m t w ^ 2 * K l m w

theorem fixed_point (m : ℤ) (hm : m ≠ 0) (v : ℝ)
    (rot : ∀ φ : ℝ, cos (m * φ) * v = v) : v = 0 := by
  have hn : (m : ℝ) ≠ 0 := by exact_mod_cast hm
  specialize rot (π/m)
  rw [mul_div_cancel₀ _ hn, cos_pi] at rot
  linarith

theorem axis (S : Modes) (K : Envelope)
    (rot : ∀ l, ∀ m ∈ ms l, ∀ w φ : ℝ, cos (m * φ) * S l m 0 w = S l m 0 w) :
    total (weighted S K) 0 = ∑' l, ∫ w, S l 0 0 w ^ 2 * K l 0 w ∂freq := by
  apply tsum_congr
  intro l
  unfold shell
  rw [Finset.sum_eq_single_of_mem (0 : ℤ) (by simp [ms])]
  · rfl
  · intro m hm hn
    have hz : ∀ w, S l m 0 w = 0 := fun w => fixed_point m hn _ (rot l m hm w)
    simp [weighted, hz]

theorem sphere (S : Modes) (H : ℕ → ℝ → ℝ) (t : ℝ)
    (add : ∀ l w, ∑ m ∈ ms l, S l m t w ^ 2 = (2 * l + 1 : ℝ)/2)
    (integ : ∀ l, ∀ m ∈ ms l, Integrable (fun w => S l m t w ^ 2 * H l w) freq) :
    total (weighted S (fun l _ => H l)) t =
      ∑' l : ℕ, ∫ w, ((2 * l + 1 : ℝ)/2) * H l w ∂freq := by
  apply tsum_congr
  intro l
  simp only [shell, weighted]
  rw [← integral_finsetSum (ms l) (integ l)]
  simp_rw [← Finset.sum_mul, add]

theorem l_one (t : ℝ) : (3/2)*cos t ^ 2 + 2 * ((3/4) * sin t ^ 2) = 3/2 := by
  linear_combination 3/2 * sin_sq_add_cos_sq t

/- Opposite signs follow only when the error intervals clear zero. -/
theorem signed (u v p q r s : ℝ)
    (hu : |u-p| ≤ r) (hv : |v-q| ≤ s) (hp : p+r < 0) (hq : 0 < q-s) :
    u < 0 ∧ 0 < v ∧ q-s-(p+r) ≤ v-u := by
  have h := (abs_le.mp hu).2
  have k := (abs_le.mp hv).1
  constructor
  · linarith
  constructor <;> linarith

theorem latitude_zero (f : Modes) (g : Envelope) (h : Dom f g)
    (p q r s : ℝ) (hp : |total f 0 - p| ≤ r) (he : |total f (π/2) - q| ≤ s)
    (hn : p+r < 0) (hx : 0 < q-s) :
    ∃ t ∈ Ioo (0 : ℝ) (π/2), total f t = 0 := by
  obtain ⟨hl, hr, _⟩ := signed _ _ _ _ _ _ hp he hn hx
  exact intermediate_value_Ioo (by positivity : (0 : ℝ) ≤ π/2) (all_cont f g h)
    (show (0 : ℝ) ∈ Ioo (total f 0) (total f (π/2)) from ⟨hl, hr⟩)

def ray (θ shearSq C T : ℝ) := -θ^2/2 - shearSq - C*T

theorem ray_gap (θ shearSq C u v p q r s : ℝ)
    (hu : |u-p| ≤ r) (hv : |v-q| ≤ s) (hp : p+r < 0) (hq : 0 < q-s) (hc : 0 < C) :
    ray θ shearSq C v < ray θ shearSq C 0 ∧
    ray θ shearSq C 0 < ray θ shearSq C u ∧
    C * (q-s-(p+r)) ≤ ray θ shearSq C u - ray θ shearSq C v := by
  obtain ⟨hl, hr, h⟩ := signed _ _ _ _ _ _ hu hv hp hq
  unfold ray
  constructor
  · linarith [mul_pos hc hr]
  constructor
  · linarith [mul_neg_of_pos_of_neg hc hl]
  linarith [mul_le_mul_of_nonneg_left h hc.le]

/- Diagonal screen Riccati data at a point. λ₁, λ₂ are the two optical
   eigenvalues, W is the free trace-free tidal coefficient. -/
theorem free_shear (a b C T rate : ℝ) :
    ∃ W x y : ℝ, x = -a^2-C*T/2-W ∧ y = -b^2-C*T/2+W ∧
      x+y = ray (a+b) ((a-b)^2/2) C T ∧ (x-y)/2 = rate := by
  let W := (b^2-a^2)/2-rate
  refine ⟨W, -a^2-C*T/2-W, -b^2-C*T/2+W, rfl, rfl, ?_, ?_⟩
  · unfold ray
    ring
  · dsimp [W]
    ring

theorem phase_cancel (D Q U X z : ℂ) (hd : D ≠ 0) (hq : Q = z*D) (hx : X = z*U) :
    X + (-Q / D) * U = 0 := by
  rw [hq, hx]
  field_simp
  ring

theorem threshold_data (z : ℂ) (c d : ℝ) (S w p : ℝ → ℝ) (D Q U X : ℝ → ℂ)
    (hc : c ≠ 0) (hd : d ≠ 0) (hn : D 0 ≠ 0) (hp0 : p 0 ≠ 0)
    (hs : ContinuousAt S 0) (hw : ContinuousAt w 0) (hp : ContinuousAt p 0)
    (hD : DifferentiableAt ℝ D 0) (hQ : DifferentiableAt ℝ Q 0)
    (hU : DifferentiableAt ℝ U 0) (hX : DifferentiableAt ℝ X 0)
    (hq : Q 0 = z * D 0) (hx : X 0 = z * U 0) :
    Tendsto (raw c d S w p D U X ((-Q / D) * U)) (𝓝[≠] 0)
      (𝓝 (reg c d S w p D U X ((-Q / D) * U) 0)) := by
  exact threshold_limit _ _ _ _ _ _ _ _ _ hc hd hn hp0 hs hw hp hD.continuousAt
    hU.continuousAt hX ((hQ.neg.div hD hn).mul hU)
    (phase_cancel _ _ _ _ z hn hq hx)

/- The spherical addition identity from the real skew ladder in m. -/
theorem skew_zero (l : ℕ) (A : ℤ → ℤ → ℝ) (v : ℤ → ℝ)
    (ha : ∀ i ∈ ms l, ∀ j ∈ ms l, A i j = -A j i) :
    ∑ i ∈ ms l, 2 * v i * (∑ j ∈ ms l, A i j * v j) = 0 := by
  simp_rw [Finset.mul_sum]
  have hs : (∑ i ∈ ms l, ∑ j ∈ ms l, 2 * v i * (A i j * v j)) =
      -(∑ i ∈ ms l, ∑ j ∈ ms l, 2 * v i * (A i j * v j)) := by
    conv_rhs => rw [Finset.sum_comm]
    simp_rw [← Finset.sum_neg_distrib]
    refine Finset.sum_congr rfl fun i hi => Finset.sum_congr rfl fun j hj => ?_
    rw [ha i hi j hj]
    ring
  linarith

theorem addition (l : ℕ) (A : ℤ → ℤ → ℝ) (s : ℤ → ℝ → ℝ)
    (ha : ∀ i ∈ ms l, ∀ j ∈ ms l, A i j = -A j i)
    (hs : ∀ t, ∀ i ∈ ms l, HasDerivAt (s i) (∑ j ∈ ms l, A i j * s j t) t)
    (hn : s 0 0 ^ 2 = (2 * l + 1 : ℝ)/2)
    (hz : ∀ i ∈ ms l, i ≠ 0 → s i 0 = 0) (t : ℝ) :
    ∑ i ∈ ms l, s i t ^ 2 = (2 * l + 1 : ℝ)/2 := by
  let F := fun x => ∑ i ∈ ms l, s i x ^ 2
  have hf : ∀ x, HasDerivAt F 0 x := by
    intro x
    rw [← skew_zero l A (fun i => s i x) ha]
    apply HasDerivAt.fun_sum
    intro i hi
    simpa using (hs x i hi).fun_pow 2
  have eq := is_const_of_deriv_eq_zero (fun x => (hf x).differentiableAt)
    (fun x => (hf x).deriv) t 0
  change F t = _
  rw [eq]
  unfold F
  rw [Finset.sum_eq_single_of_mem (0 : ℤ) (by simp [ms])]
  · exact hn
  · intro i hi hne
    simp [hz i hi hne]

theorem spin_root (F : ℝ → ℝ) (a b : ℝ) (h : a ≤ b) (hc : ContinuousOn F (Icc a b))
    (ha : 0 < F a) (hb : F b < 0) (hm : StrictAntiOn F (Icc a b)) :
    ∃! x, x ∈ Ioo a b ∧ F x = 0 := by
  obtain ⟨x, hx, he⟩ := intermediate_value_Ioo' h hc (show (0 : ℝ) ∈ Ioo (F b) (F a) from ⟨hb, ha⟩)
  refine ⟨x, ⟨hx, he⟩, ?_⟩
  rintro y ⟨hy, hy'⟩
  exact hm.injOn (Ioo_subset_Icc_self hy) (Ioo_subset_Icc_self hx) (hy'.trans he.symm)

/- Determinants of two radial columns at the same matching point. -/
def J (f g : ℂ) := (conj f * g).im
def det (f g u v : ℂ) := f*v-g*u

theorem det_gap (f g u v : ℂ) :
    normSq (det f g u v) - normSq (det (conj f) (conj g) u v) =
      -4 * J f g * J u v := by
  simp [det, J, Complex.normSq_apply]
  ring

theorem ext_current (f g u v : ℂ) (k w : ℝ)
    (hf : J f g = -k) (hu : J u v = w) :
    normSq (det f g u v) - normSq (det (conj f) (conj g) u v) = 4*k*w := by
  rw [det_gap, hf, hu]
  ring

theorem int_current (f g u v : ℂ) (k p : ℝ)
    (hf : J f g = -k) (hu : J u v = -p) :
    normSq (det f g (conj u) (conj v) / (2 * Complex.I)) -
      normSq (conj (det u v f g / (2 * Complex.I))) = k*p := by
  have he : det f g (conj u) (conj v) = conj (det (conj f) (conj g) u v) := by
    simp [det]
  have hq : det u v f g = -det f g u v := by
    unfold det
    ring
  have hd := det_gap f g u v
  rw [hf, hu] at hd
  rw [he, hq, Complex.normSq_conj, map_div₀, map_div₀, Complex.normSq_neg,
    Complex.normSq_conj, Complex.normSq_mul, Complex.normSq_I]
  norm_num
  linarith

theorem det_nonzero (f g u v : ℂ) (hf : f ≠ 0 ∨ g ≠ 0)
    (hj : J f g = 0) (ho : J u v ≠ 0) : det f g u v ≠ 0 := by
  intro hd
  have hj' : f.re*g.im - f.im*g.re = 0 := by
    simpa [J, sub_eq_add_neg] using hj
  have h1 := congrArg Complex.re hd
  have h2 := congrArg Complex.im hd
  simp only [det, Complex.sub_re, Complex.mul_re, Complex.zero_re, Complex.sub_im,
    Complex.mul_im, Complex.zero_im] at h1 h2
  have hz : u.re*v.im-u.im*v.re ≠ 0 := by simpa [J, sub_eq_add_neg] using ho
  rcases hf with h | h
  · have hn := mt Complex.normSq_eq_zero.mp h
    apply mul_ne_zero hn hz
    rw [Complex.normSq_apply]
    linear_combination (u.re^2+u.im^2)*hj' +
      (-f.re*u.im-f.im*u.re)*h1 + (f.re*u.re-f.im*u.im)*h2
  · have hn := mt Complex.normSq_eq_zero.mp h
    apply mul_ne_zero hn hz
    rw [Complex.normSq_apply]
    linear_combination (v.re^2+v.im^2)*hj' +
      (-g.re*v.im-g.im*v.re)*h1 + (g.re*v.re-g.im*v.im)*h2

theorem in_factor (D Q U : ℂ) (k w : ℝ) (hd : D ≠ 0) (hk : k ≠ 0)
    (hj : normSq D - normSq Q = 4*k*w) :
    (normSq U - normSq ((-Q/D)*U))/k = 4*w * normSq U / normSq D := by
  have hn := mt Complex.normSq_eq_zero.mp hd
  rw [Complex.normSq_mul, map_div₀, Complex.normSq_neg]
  field_simp
  linear_combination normSq U * hj

theorem exponential_form (a b k t : ℝ) (hk : k ≠ 0) (ht : t ≠ 0) :
    (cosh t * a + 2*b)/(k*sinh t) =
      ((1+exp (-t)^2)*a + 4*exp (-t)*b)/(k*(1-exp (-t)^2)) := by
  have he := exp_ne_zero t
  have h : exp t - (exp t)⁻¹ ≠ 0 := by
    have hs := sinh_ne_zero.mpr ht
    rw [sinh_eq, exp_neg] at hs
    exact fun eq => hs (by simp [eq])
  have hn : 1 - (exp t)⁻¹^2 ≠ 0 := by
    intro hh
    apply h
    field_simp at hh ⊢
    linarith
  rw [cosh_eq, sinh_eq, exp_neg]
  field_simp
  ring

theorem exp_gap (t : ℝ) (ht : t ≠ 0) : 1 - exp (-t)^2 ≠ 0 := by
  intro he
  have hn := exp_pos (-t)
  have he' : exp (-t) = 1 := by nlinarith
  exact ht (neg_eq_zero.mp (exp_injective (he'.trans exp_zero.symm)))

theorem raw_reduced (c d : ℝ) (S w p : ℝ → ℝ) (D U X Q : ℝ → ℂ) (k : ℝ)
    (hc : c ≠ 0) (hd : d ≠ 0) (hk : k ≠ 0) (hp : p k ≠ 0) (hD : D k ≠ 0)
    (ext : normSq (D k) - normSq (Q k) = 4*k*(w k))
    (int : normSq (U k) - normSq (X k) = k*(p k)) :
    raw c d S w p D U X ((-Q / D) * U) k =
      S k ^ 2 * (2 * (normSq (X k + exp (-(c*k)) • ((-Q k/D k)*U k)) /
        (k*(1-exp (-(c*k))^2)) - p k * exp (-(d*p k))^2/(1-exp (-(d*p k))^2))) := by
  have hi' := exponential_form (p k) 0 1 (d*p k) one_ne_zero (mul_ne_zero hd hp)
  simp only [one_mul, mul_zero, add_zero] at hi'
  rw [mul_comm (cosh (d*p k)) _, mul_comm (1+_) _] at hi'
  have he := exp_gap _ (mul_ne_zero hc hk)
  have hi := exp_gap _ (mul_ne_zero hd hp)
  rw [raw, Pi.mul_apply, Pi.div_apply, Pi.neg_apply, infinity_at _ _ _ _ hk,
      ← in_factor _ _ _ _ _ hD hk ext, exponential_form _ _ _ _ hk (mul_ne_zero hc hk),
      hi', vacuum_cancel _ _ _ _ _ _ _ int hk he hi]

/- The two rescalings used by the panel calculation. -/
def bose (β w : ℝ) := 1 / dslope (fun x : ℝ => exp (β*x)) 0 w

theorem bose_zero (β : ℝ) : bose β 0 = 1/β := by
  rw [bose, dslope_same, ((hasDerivAt_id' (0 : ℝ)).const_mul β).exp.deriv]
  simp

theorem bose_at (β w : ℝ) (hw : w ≠ 0) : bose β w = w/(exp (β*w)-1) := by
  simp [bose, dslope_of_ne _ hw, slope_def_field, div_div_eq_mul_div]

theorem bose_cont (β : ℝ) (hβ : β ≠ 0) : ContinuousAt (bose β) 0 := by
  have he := ((hasDerivAt_id' (0 : ℝ)).const_mul β).exp
  apply ContinuousAt.div continuousAt_const (continuousAt_dslope_same.mpr he.differentiableAt)
  simpa [dslope_same, he.deriv] using hβ

theorem exp_two_mul (t : ℝ) : exp (2*t) = exp t ^ 2 := by
  rw [two_mul, exp_add, pow_two]

theorem pos_branch (c k : ℝ) (X Y : ℂ) (hc : c ≠ 0) (hk : k ≠ 0) :
    normSq (X + exp (-(c*k)) • Y)/(k*(1-exp (-(c*k))^2)) =
      bose (2*c) (-k) * normSq (k⁻¹ • (X + exp (-(c*k)) • Y)) := by
  have he := exp_gap _ (mul_ne_zero hc hk)
  rw [bose_at _ _ (neg_ne_zero.mpr hk), show (2*c)*(-k) = 2*(-(c*k)) by ring,
      exp_two_mul, Complex.real_smul (x := k⁻¹), Complex.normSq_mul,
      Complex.normSq_ofReal, show exp (-(c*k))^2 - 1 = -(1-exp (-(c*k))^2) by ring]
  field_simp

theorem neg_branch (c k : ℝ) (X Y : ℂ) (hc : c ≠ 0) (hk : k ≠ 0) :
    normSq (X + exp (-(c*k)) • Y)/(k*(1-exp (-(c*k))^2)) =
      bose (2*c) k * normSq (k⁻¹ • (exp (c*k) • X + Y)) := by
  have he := exp_gap _ (mul_ne_zero hc hk)
  have hn := exp_ne_zero (c*k)
  have hf : exp (c*k)^2 - 1 ≠ 0 := by
    intro ht
    apply he
    rw [exp_neg, inv_pow, sub_eq_zero.mp ht]
    simp
  have hz : exp (c*k) • X + Y = exp (c*k) • (X + exp (-(c*k)) • Y) := by
    rw [smul_add, smul_smul, exp_neg, mul_inv_cancel₀ hn, one_smul]
  rw [bose_at _ _ hk, show (2*c)*k = 2*(c*k) by ring, exp_two_mul, hz,
      Complex.real_smul (x := k⁻¹), Complex.normSq_mul, Complex.normSq_ofReal,
      Complex.real_smul (x := exp (c*k)), Complex.normSq_mul, Complex.normSq_ofReal,
      exp_neg]
  field_simp

theorem bose_sub (d p : ℝ) (hp : p ≠ 0) :
    p * exp (-(d*p))^2 / (1 - exp (-(d*p))^2) = bose (2*d) p := by
  have hn := exp_ne_zero (d*p)
  rw [bose_at _ _ hp, show (2*d)*p = 2*(d*p) by ring, exp_two_mul, exp_neg, inv_pow,
    ← div_eq_mul_inv, div_div, mul_sub, mul_one, mul_inv_cancel₀ (pow_ne_zero 2 hn)]

/- A sufficient all-m tail certificate. No summability hypothesis enters
   the per-mode criterion. Count every m, including the extreme pair. -/
theorem geometric_moment (q : ℝ) (hq : 0 ≤ q) (hl : q < 1) :
    HasSum (fun j : ℕ => j * q^j) (q/(1-q)^2) := by
  have hn : ‖q‖ < 1 := by rwa [Real.norm_eq_abs, abs_of_nonneg hq]
  have hs : Summable (fun j : ℕ => j * q^j) := by
    simpa using (summable_norm_pow_mul_geometric_of_norm_lt_one 1 hn).of_norm
  let t := ∑' j : ℕ, j * q^j
  have eq : t = q * (t + (1-q)⁻¹) := by
    have hu : HasSum (fun j : ℕ => (↑(j+1) : ℝ) * q^(j+1)) (q * (t + (1-q)⁻¹)) := by
      convert (hs.hasSum.add (hasSum_geometric_of_lt_one hq hl)).mul_left q using 1
      ext j
      simp only [Nat.cast_add, Nat.cast_one, pow_succ]
      ring
    change (∑' j : ℕ, j * q^j) = _
    rw [hs.tsum_eq_zero_add]
    simpa using hu.tsum_eq
  have he : t = q/(1-q)^2 := by
    have hz : 1-q ≠ 0 := by linarith
    field_simp at eq ⊢
    linarith
  rw [← he]
  exact hs.hasSum

theorem weighted_geometric (N : ℕ) (B q : ℝ) (hq : 0 ≤ q) (hl : q < 1) :
    HasSum (fun j : ℕ => (2 * ((j+N : ℕ) : ℝ) + 1) * (B*q^j))
      (B*((2*N+1 : ℝ)/(1-q)+2*q/(1-q)^2)) := by
  convert ((((hasSum_geometric_of_lt_one hq hl).mul_left (2 * N + 1 : ℝ)).add
    ((geometric_moment q hq hl).mul_left 2)).mul_left B) using 1
  · ext j
    push_cast
    ring
  · ring

theorem mode_count (l : ℕ) : (ms l).card = 2*l+1 := by
  rw [ms, Int.card_Icc]
  omega

theorem per_mode (g : Envelope) (N : ℕ) (B q : ℝ)
    (bound : ∀ j : ℕ, ∀ m ∈ ms (j+N), |∫ w, g (j+N) m w ∂freq| ≤ B*q^j)
    (j : ℕ) : ‖cost g (j+N)‖ ≤ (2 * ((j+N : ℕ) : ℝ) + 1) * (B*q^j) := by
  rw [cost, Real.norm_eq_abs]
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  apply (Finset.sum_le_sum (bound j)).trans
  rw [Finset.sum_const, nsmul_eq_mul, mode_count]
  push_cast
  exact le_rfl

theorem finite_from_modes (g : Envelope) (N : ℕ) (B q : ℝ) (hq : 0 ≤ q) (hl : q < 1)
    (bound : ∀ j : ℕ, ∀ m ∈ ms (j+N), |∫ w, g (j+N) m w ∂freq| ≤ B*q^j) :
    Summable (cost g) := by
  exact (summable_nat_add_iff N).mp
    ((weighted_geometric N B q hq hl).summable.of_norm_bounded (per_mode g N B q bound))

theorem all_m_error (f : Modes) (g : Envelope) (h : Dom f g) (t : ℝ) (ht : t ∈ band)
    (N : ℕ) (B q : ℝ) (hq : 0 ≤ q) (hl : q < 1)
    (bound : ∀ j : ℕ, ∀ m ∈ ms (j+N), |∫ w, g (j+N) m w ∂freq| ≤ B*q^j) :
    |total f t - ∑ l ∈ Finset.range N, shell f l t| ≤ B*((2*N+1 : ℝ)/(1-q)+2*q/(1-q)^2) := by
  apply (truncation f g h t ht N).trans
  apply (le_abs_self _).trans
  rw [← Real.norm_eq_abs]
  exact ((summable_nat_add_iff N).mpr h.finite).hasSum.norm_le_of_bounded
    (weighted_geometric N B q hq hl) (per_mode g N B q bound)

end FluxCore
