import Mathlib
open Set
namespace FiniteSpin
set_option maxHeartbeats 3000000
set_option maxRecDepth 8192

structure Row where
  l : ℕ
  r : ℕ
  gain : ℕ
  direct : ℕ
  high : ℕ
  rest : ℕ
  tail : ℕ
  net : ℕ

noncomputable def spin (n : ℕ) : ℝ := 4000000*n / (4000000000000 + (n:ℝ)^2)

theorem spin_order {i j : ℕ} (h : 2000000 ≤ i) (h' : i ≤ j) :
    spin j ≤ spin i := by
  have a : (2000000:ℝ) ≤ i := by exact_mod_cast h
  have b : (i:ℝ) ≤ j := by exact_mod_cast h'
  have p : (4000000000000:ℝ) ≤ (i:ℝ)*j := by nlinarith
  unfold spin
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  nlinarith [mul_nonneg (sub_nonneg.mpr b) (sub_nonneg.mpr p)]

def tiles (g last : ℕ) : ℕ → List Row → Bool
  | start, [] => decide (start = last)
  | start, i :: t =>
    decide (2000000 ≤ i.l ∧ i.l < i.r ∧ i.r = start ∧ g ≤ i.net ∧
      i.net + i.direct + i.high + i.rest + i.tail = i.gain) &&
      tiles g last i.l t

/-- The state and spectral analysis supply these real inequalities. -/
def Estimate (i : Row) (value : ℝ) : Prop :=
  ∃ F D H P T : ℝ, (i.gain:ℝ) ≤ F ∧ D ≤ i.direct ∧ H ≤ i.high ∧
    P ≤ i.rest ∧ T ≤ i.tail ∧ F-D-H-P-T ≤ 1000000*value

def Inputs (C : ℝ → ℝ → ℝ) (s : List Row) : Prop :=
  ∀ i ∈ s, ∀ a ∈ Icc (spin i.r) (spin i.l),
    a ≤ 1/2 → ∀ θ ∈ Icc 0 (Real.pi/2), Estimate i (C a θ)

theorem covers {g last start : ℕ} {s : List Row} (h : tiles g last start s = true)
    (hs : s ≠ []) (a : ℝ) (ha : a ∈ Icc (spin start) (spin last)) :
    ∃ i ∈ s, a ∈ Icc (spin i.r) (spin i.l) ∧ g ≤ i.net ∧
      i.net + i.direct + i.high + i.rest + i.tail = i.gain := by
  induction s generalizing start with
  | nil => contradiction
  | cons i t ih =>
    rw [tiles, Bool.and_eq_true, decide_eq_true_eq] at h
    obtain ⟨⟨hl, hw, hr, hg, hb⟩, ht⟩ := h
    subst start
    rcases le_or_gt a (spin i.l) with hu | hu
    · exact ⟨i, by simp, ⟨ha.1,hu⟩,hg,hb⟩
    · have hne : t ≠ [] := by
        intro he
        rw [he, tiles, decide_eq_true_eq] at ht
        exact (not_le.mpr hu) (by rw [ht]; exact ha.2)
      obtain ⟨j,hj,hx,hg',hb'⟩ := ih ht hne ⟨hu.le,ha.2⟩
      exact ⟨j,List.mem_cons_of_mem _ hj,hx,hg',hb'⟩

theorem uniform {g last start : ℕ} {s : List Row}
    (h : tiles g last start s = true) (hs : s ≠ []) (C : ℝ → ℝ → ℝ)
    (est : Inputs C s) (a : ℝ) (ha : a ∈ Icc (spin start) (spin last))
    (hbnd : a ≤ 1/2) (θ : ℝ) (ht : θ ∈ Icc 0 (Real.pi/2)) :
    (g:ℝ)/1000000 ≤ C a θ := by
  obtain ⟨i,hi,hx,hg,hb⟩ := covers h hs a ha
  have ge : (g:ℝ) ≤ i.net := by exact_mod_cast hg
  have eq : (i.net:ℝ)+i.direct+i.high+i.rest+i.tail = i.gain := by exact_mod_cast hb
  obtain ⟨F,D,H,P,T,hF,hD,hH,hP,hT,hv⟩ := est i hi a hx hbnd θ ht
  linarith

theorem adjacent {a b c : ℝ} (hab : a ≤ b) (hbc : b ≤ c) :
    Icc a b ∪ Icc b c = Icc a c := by
  ext x
  simp only [mem_union,mem_Icc]
  constructor
  · rintro (⟨h,k⟩ | ⟨h,k⟩) <;> constructor <;> linarith
  · rintro ⟨h,k⟩
    rcases le_total x b with h' | h'
    · exact Or.inl ⟨h,h'⟩
    · exact Or.inr ⟨h',k⟩

/-- Key pointwise lemma: adding a positive real Q to w² can only shrink |Im|. Real and imaginary parts of u² = w² + Q. -/
theorem im_shrinks (x y p v Q : ℝ) (hQ : 0 < Q) (hv : v ≠ 0) (hre : x ^ 2 - y ^ 2 = p ^ 2 - v ^ 2 + Q) (him : x * y = p * v) :
    y ^ 2 < v ^ 2 := by
  by_contra hn
  push Not at hn
  have hv2 : 0 < v ^ 2 := by positivity
  have hx : p ^ 2 < x ^ 2 := by linarith
  have h1 : p ^ 2 * v ^ 2 < x ^ 2 * v ^ 2 := mul_lt_mul_of_pos_right hx hv2
  have h2 : x ^ 2 * v ^ 2 ≤ x ^ 2 * y ^ 2 := mul_le_mul_of_nonneg_left hn (sq_nonneg x)
  have h3 : x ^ 2 * y ^ 2 = p ^ 2 * v ^ 2 := by rw [← mul_pow, him, mul_pow]
  linarith

/-- Complex form of the same statement. -/
theorem im_sqrt_lt (u w : ℂ) (Q : ℝ) (hQ : 0 < Q) (hw : w.im ≠ 0) (h : u ^ 2 = w ^ 2 + (Q : ℂ)) : u.im ^ 2 < w.im ^ 2 := by
  have h1 := congrArg Complex.re h
  have h2 := congrArg Complex.im h
  simp only [pow_two, Complex.mul_re, Complex.mul_im, Complex.add_re, Complex.add_im, Complex.ofReal_re, Complex.ofReal_im] at h1 h2
  exact im_shrinks u.re u.im w.re w.im Q hQ hw (by nlinarith) (by linarith)


theorem quantitative (x y p v Q : ℝ)
    (hre : x ^ 2 - y ^ 2 = p ^ 2 - v ^ 2 + Q) (him : x*y = p*v) :
    y^2 * (p^2 + v^2 + Q) ≤ v^2 * (p^2 + v^2) := by
  have prod : x^2 * y^2 = p^2 * v^2 := by rw [← mul_pow, him, mul_pow]
  have deficit : (v^2-y^2)*(p^2+y^2) = Q*y^2 := by
    linear_combination y^2 * hre - prod
  nlinarith only [deficit, sq_nonneg (v^2-y^2)]

theorem attenuation (w q r k : ℝ) (hw : 0 < w)
    (hr : r ≤ -k*q) : Real.exp (w*r) ≤ Real.exp (-k*(w*q)) := by
  apply Real.exp_le_exp.mpr
  convert mul_le_mul_of_nonneg_left hr hw.le using 1
  ring

end FiniteSpin
#print axioms FiniteSpin.im_sqrt_lt
#print axioms FiniteSpin.quantitative
#print axioms FiniteSpin.attenuation
#print axioms FiniteSpin.spin_order
#print axioms FiniteSpin.covers
#print axioms FiniteSpin.uniform
#print axioms FiniteSpin.adjacent
