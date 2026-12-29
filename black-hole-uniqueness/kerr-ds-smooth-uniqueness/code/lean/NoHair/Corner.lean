module

public import Mathlib.Analysis.Complex.Basic
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.LinearCombination
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.Ring

@[expose] public section
noncomputable section
namespace NoHair
open Complex Filter Topology

/-- The scaled matrix is [-a,b;b,c]. Its determinant is -delta. -/
def delta (a b c : ℝ) := a*c+b^2

theorem inverse_rows {a b c : ℝ} (hd : delta a b c ≠ 0) :
    let D := delta a b c;
    -a*(-c/D)+b*(b/D) = 1 ∧ -a*(b/D)+b*(a/D) = 0 ∧
    b*(-c/D)+c*(b/D) = 0 ∧ b*(b/D)+c*(a/D) = 1 := by
  dsimp only
  constructor
  · field_simp
    unfold delta
    ring
  refine ⟨by ring, by ring, ?_⟩
  field_simp
  unfold delta
  ring

def inverseGram (a b c : ℝ) (x y : ℂ) : ℂ :=
  let D := delta a b c;
  -(↑(c/D) : ℂ)*x^2 + 2*↑(b/D)*x*y + ↑(a/D)*y^2

def auxNorm (x y : ℂ) := Real.sqrt (normSq x + normSq y)

theorem inverse_expansion (a b c u v : ℝ) (x y : ℂ) :
    (inverseGram a b c (↑u*x) (↑v*y)).re =
    -(c/delta a b c*(x^2).re)*u^2 + 2*(b/delta a b c*(x*y).re)*u*v +
      (a/delta a b c*(y^2).re)*v^2 := by
  simp [inverseGram, pow_two]
  ring

theorem two_scale {A B C k : ℝ} (ha : 2*k ≤ A) (hb : |B| ≤ k) (hc : 2*k ≤ C)
    (u v : ℝ) : -A*u^2 + 2*B*u*v + -C*v^2 ≤ -k*(u^2+v^2) := by
  have H := mul_le_mul_of_nonneg_right hb (show 0 ≤ |2*u*v| from abs_nonneg _)
  rw [← abs_mul, abs_mul (2*u), abs_mul 2, abs_of_pos (by norm_num : (0:ℝ)<2)] at H
  have hk := (abs_nonneg B).trans hb
  have e : 2*|u| * |v| ≤ u^2+v^2 := by
    nlinarith [sq_nonneg (|u| - |v|), sq_abs u, sq_abs v]
  linarith only [(le_abs_self _).trans H, mul_le_mul_of_nonneg_left e hk,
    mul_le_mul_of_nonneg_right ha (sq_nonneg u), mul_le_mul_of_nonneg_right hc (sq_nonneg v)]

theorem aux_bound {x y : ℂ} {K : ℝ} (hx : normSq x ≤ K) (hy : normSq y ≤ K)
    (u v : ℝ) : auxNorm (↑u*x) (↑v*y) ≤ Real.sqrt K * Real.sqrt (u^2+v^2) := by
  have hk := (normSq_nonneg x).trans hx
  rw [← Real.sqrt_mul hk]
  unfold auxNorm
  apply Real.sqrt_le_sqrt
  rw [normSq_mul, normSq_mul, normSq_ofReal, normSq_ofReal]
  linarith only [mul_le_mul_of_nonneg_left hx (sq_nonneg u),
    mul_le_mul_of_nonneg_left hy (sq_nonneg v)]

variable {ι : Type*} {l : Filter ι} {a b c : ι → ℝ} {a₀ c₀ : ℝ}
  {x y : ι → ℂ} {X Y : ℂ}

theorem delta_limit (ha : Tendsto a l (𝓝 a₀)) (hb : Tendsto b l (𝓝 0))
    (hc : Tendsto c l (𝓝 c₀)) :
    Tendsto (fun i => delta (a i) (b i) (c i)) l (𝓝 (a₀*c₀)) := by
  simpa [delta] using (ha.mul hc).add (hb.pow 2)

/-- Uniform in *both* inverse scales. The isotropy limits are supplied only
through the real parts of their bilinear squares, allowing either sign. -/
theorem moving_corner (ha : Tendsto a l (𝓝 a₀)) (hb : Tendsto b l (𝓝 0))
    (hc : Tendsto c l (𝓝 c₀)) (h₁ : 0 < a₀) (h₂ : 0 < c₀)
    (hx : Tendsto x l (𝓝 X)) (hy : Tendsto y l (𝓝 Y))
    (hX : 0 < (X^2).re) (hY : (Y^2).re < 0) :
    ∃ k K : ℝ, 0 < k ∧ 0 < K ∧ ∀ᶠ i in l,
      0 < delta (a i) (b i) (c i) ∧ ∀ u v : ℝ,
      (inverseGram (a i) (b i) (c i) (↑u*x i) (↑v*y i)).re ≤ -k*(u^2+v^2) ∧
      auxNorm (↑u*x i) (↑v*y i) ≤ K * Real.sqrt (u^2+v^2) := by
  have hd := delta_limit ha hb hc
  have hd₀ := mul_pos h₁ h₂
  let A := c₀/(a₀*c₀)*(X^2).re
  let C := -(a₀/(a₀*c₀)*(Y^2).re)
  have hA : 0 < A := mul_pos (div_pos h₂ hd₀) hX
  have hC : 0 < C := neg_pos.mpr (mul_neg_of_pos_of_neg (div_pos h₁ hd₀) hY)
  let k := min A C / 3
  have hk : 0 < k := by unfold k; positivity
  have hka : 2*k < A := by unfold k; linarith [min_le_left A C]
  have hkc : 2*k < C := by unfold k; linarith [min_le_right A C]
  have ta := (hc.div hd hd₀.ne').mul (continuous_re.continuousAt.tendsto.comp (hx.pow 2))
  have tc := ((ha.div hd hd₀.ne').mul (continuous_re.continuousAt.tendsto.comp (hy.pow 2))).neg
  have tb := ((hb.div hd hd₀.ne').mul (continuous_re.continuousAt.tendsto.comp (hx.mul hy))).abs
  let K := normSq X + normSq Y + 1
  have hkx : normSq X < K := by unfold K; linarith [normSq_nonneg Y]
  have hky : normSq Y < K := by unfold K; linarith [normSq_nonneg X]
  have hK := lt_of_le_of_lt (normSq_nonneg X) hkx
  refine ⟨k, Real.sqrt K, hk, Real.sqrt_pos.mpr hK, ?_⟩
  filter_upwards [hd.eventually_const_lt hd₀, ta.eventually_const_lt hka,
    tc.eventually_const_lt hkc, tb.eventually_lt_const (show |0/(a₀*c₀)*(X*Y).re| < k by simpa),
    (continuous_normSq.continuousAt.tendsto.comp hx).eventually_lt_const hkx,
    (continuous_normSq.continuousAt.tendsto.comp hy).eventually_lt_const hky]
    with i hi hAi hCi hBi hxi hyi
  refine ⟨hi, fun u v => ⟨?_, aux_bound hxi.le hyi.le u v⟩⟩
  rw [inverse_expansion]
  simpa only [neg_neg, Pi.div_apply, Function.comp_apply] using
    two_scale hAi.le hBi.le hCi.le u v

/-- At a single edge one of the normalized components tends to zero.
Both cases use the same common inverse scale. -/
theorem moving_edge (ha : Tendsto a l (𝓝 a₀)) (hb : Tendsto b l (𝓝 0))
    (hc : Tendsto c l (𝓝 c₀)) (h₁ : 0 < a₀) (h₂ : 0 < c₀)
    (hx : Tendsto x l (𝓝 X)) (hy : Tendsto y l (𝓝 Y))
    (he : (0 < (X^2).re ∧ Y = 0) ∨ (X = 0 ∧ (Y^2).re < 0)) :
    ∃ k K : ℝ, 0 < k ∧ 0 < K ∧ ∀ᶠ i in l,
      0 < delta (a i) (b i) (c i) ∧ ∀ u : ℝ,
      (inverseGram (a i) (b i) (c i) (↑u*x i) (↑u*y i)).re ≤ -k*u^2 ∧
      auxNorm (↑u*x i) (↑u*y i) ≤ K * |u| := by
  have hd := delta_limit ha hb hc
  have hd₀ := mul_pos h₁ h₂
  have ta := (hc.div hd hd₀.ne').mul (continuous_re.continuousAt.tendsto.comp (hx.pow 2))
  have tc := (ha.div hd hd₀.ne').mul (continuous_re.continuousAt.tendsto.comp (hy.pow 2))
  have tb := (hb.div hd hd₀.ne').mul (continuous_re.continuousAt.tendsto.comp (hx.mul hy))
  have ht := (ta.neg.add (tb.const_mul 2)).add tc
  let J := -(c₀/(a₀*c₀)*(X^2).re)+2*(0/(a₀*c₀)*(X*Y).re)+a₀/(a₀*c₀)*(Y^2).re
  have hj : J < 0 := by
    rcases he with ⟨h, rfl⟩ | ⟨rfl, h⟩
    · simpa [J] using mul_pos (div_pos h₂ hd₀) h
    · simpa [J] using mul_neg_of_pos_of_neg (div_pos h₁ hd₀) h
  let K := normSq X + normSq Y + 1
  have hK : 0 < K := by unfold K; linarith [normSq_nonneg X, normSq_nonneg Y]
  refine ⟨-(J/2), Real.sqrt K, by linarith, Real.sqrt_pos.mpr hK, ?_⟩
  filter_upwards [hd.eventually_const_lt hd₀, ht.eventually_lt_const (show J < J/2 by linarith),
    ((continuous_normSq.continuousAt.tendsto.comp hx).add
      (continuous_normSq.continuousAt.tendsto.comp hy)).eventually_lt_const
        (show normSq X + normSq Y < K by unfold K; linarith)] with i hi hti hki
  refine ⟨hi, fun u => ⟨?_, ?_⟩⟩
  · rw [inverse_expansion, neg_neg]
    simp only [Pi.div_apply, Function.comp_apply] at hti
    linarith only [mul_le_mul_of_nonneg_right hti.le (sq_nonneg u)]
  · rw [← Real.sqrt_sq_eq_abs, ← Real.sqrt_mul hK.le]
    apply Real.sqrt_le_sqrt
    simp only [normSq_mul, normSq_ofReal]
    simp only [Function.comp_apply] at hki
    linarith only [mul_le_mul_of_nonneg_right hki.le (sq_nonneg u)]

theorem edge_sign {V G : ℂ} {k C L : ℝ} (hL : 1 ≤ L) (hc : 0 ≤ C)
    (hl : C < 2*k*L) (hg : G.re ≤ -k*L^2)
    (hr : (V - 4*G).re ≤ C*(1+L)) : V.re < 0 := by
  simp at hr
  nlinarith [mul_lt_mul_of_pos_right hl (show 0 < L by linarith)]
end NoHair
