import Closure
open Real Filter Topology
noncomputable section
namespace YM
set_option maxHeartbeats 2000000

/-- After taking absolute values, the charged contributions are at most
    q times the neutral trace. The denominator is at least 1-q in those units. -/
theorem neutral_fraction {c d q : ℝ} (hc : 0 ≤ c) (_hd : 0 < d)
    (hq : q < 1) (num : c ≤ q) (den : 1-q ≤ d) :
    c/d ≤ q/(1-q) := by
  exact (div_le_div_of_nonneg_left hc (by linarith) den).trans
    (div_le_div_of_nonneg_right num (by linarith))

theorem layer_product (s : Finset ℕ) (f : ℕ → ℝ) (B : ℝ)
    (bound : ∀ i ∈ s, |f i| ≤ B) :
    |∏ i ∈ s, f i| ≤ B^s.card := by
  rw [Finset.abs_prod]
  simpa using Finset.prod_le_prod₀ (fun i _ => abs_nonneg (f i)) bound

theorem endpoint_transport {p Q y z w : ℝ} {a : ℕ}
    (hp : 0 < p) (h1 : p ≤ 1) (hy : 0 < y)
    (hq : 0 ≤ Q) (hc : Q ≤ 5/1000) (comp : Q ≤ 795/1000*y)
    (low : p^a*y ≤ z) (high : w ≤ (p^(4*a)*Q)/(1-p^(4*a)*Q)) :
    w < 4/5*z := by
  have h : p^(4*a) ≤ p^a := pow_le_pow_of_le_one hp.le h1 (by omega)
  have he := mul_le_mul_of_nonneg_right h hq
  have hu : p^(4*a)*Q ≤ 5/1000 :=
    (mul_le_of_le_one_left hq (pow_le_one₀ hp.le h1)).trans hc
  have hl := mul_le_mul_of_nonneg_left comp (pow_nonneg hp.le a)
  have hz : 0 < z := lt_of_lt_of_le (by positivity) low
  apply high.trans_lt
  rw [div_lt_iff₀ (by linarith)]
  linarith [mul_le_mul_of_nonneg_right hu hz.le]

theorem tail_input {J Q y : ℝ} {a : ℕ} (hj : 0 ≤ J) (hu : J ≤ 1/2)
    (hy : 0 ≤ y) (ha : 4 ≤ a) (h : Q ≤ 2*J^a*y) : Q ≤ 795/1000*y := by
  have p := support_order hj hu ha (by norm_num)
  linarith [mul_le_mul_of_nonneg_right p hy]

/-- Q and y are the two endpoint envelopes in the paper. -/
theorem all_sizes (p : ℝ) (Q y z : ℕ → ℝ) (hp : 0 < p) (h1 : p ≤ 1)
    (data : ∀ L ≥ 2, 0 < y L ∧ 0 ≤ Q L ∧ Q L ≤ 5/1000 ∧
       p^(L^2)*y L ≤ z L ∧ z (2*L) ≤ p^(4*L^2)*Q L/(1-p^(4*L^2)*Q L))
    (small : ∀ L ≥ 2, L < 24 → Q L ≤ 795/1000*y L)
    (large : ∀ L ≥ 24, ∃ J : ℝ, 0 ≤ J ∧ J ≤ 1/2 ∧ Q L ≤ 2*J^(L^2)*y L) :
    ∀ L ≥ 2, z (2*L) < 4/5*z L := by
  intro L h
  obtain ⟨a,b,c,d,e⟩ := data L h
  refine endpoint_transport hp h1 a b c ?_ d e
  by_cases k : L < 24
  · exact small L h k
  obtain ⟨J,f,g,i⟩ := large L (by omega)
  exact tail_input f g a.le (by nlinarith) i

theorem derivative_margin {n a b : ℝ} (hn : 44 ≤ n)
    (h : (n+1)*(a-3*(1162/1000)/n) ≤ n*b) :
    (n+1)*(a-357/100) ≤ n*(b-357/100) := by
  have pn : 0 < n := by linarith
  field_simp at h
  apply le_of_mul_le_mul_left _ pn
  nlinarith

theorem radius_growth (f : ℕ → ℝ) (N : ℕ) (hn : 44 ≤ N) (hs : 0 < f N)
    (step : ∀ k ≥ N, 0 < f k → ((k:ℝ)+1)*f k ≤ k*f (k+1)) :
    ∀ k ≥ N, 0 < f k ∧ (k:ℝ)*f N ≤ N*f k := by
  intro k hk
  induction k,hk using Nat.le_induction with
  | base => exact ⟨hs,le_rfl⟩
  | succ k h ih =>
    have pk : (0:ℝ) < k := by exact_mod_cast (show 0 < k by omega)
    have inc := step k h ih.1
    have more : f k < f (k+1) := by
      apply lt_of_mul_lt_mul_left _ pk.le
      linarith [ih.1]
    refine ⟨ih.1.trans more,?_⟩
    push_cast
    apply le_of_mul_le_mul_left _ pk
    linarith [mul_le_mul_of_nonneg_left ih.2 (show (0:ℝ) ≤ k+1 by positivity),
      mul_le_mul_of_nonneg_left inc (Nat.cast_nonneg (α := ℝ) N)]

theorem strict_doubling (f : ℕ → ℝ) (N : ℕ) (hn : 44 ≤ N) (hs : 0 < f N)
    (step : ∀ k ≥ N, 0 < f k → ((k:ℝ)+1)*f k ≤ k*f (k+1)) :
    2*f N ≤ f (2*N) ∧ f N < f (2*N) := by
  have h := (radius_growth f N hn hs step (2*N) (by omega)).2
  push_cast at h
  have a : 2*f N ≤ f (2*N) := by
    apply le_of_mul_le_mul_left _ (show (0:ℝ) < N by exact_mod_cast (show 0<N by omega))
    linarith
  exact ⟨a,by linarith⟩

/-- Only the seed is admitted as a leaf. Later bounds must be obtained
    from time, permutation/rotation or auxiliary-slice data. -/
inductive Tree (seed r0 : ℝ) : ℝ → ℝ → Prop
 | init : Tree seed r0 seed r0
 | push {a b x y : ℝ} (p : Tree seed r0 a x) (hx : 0 ≤ x) (hy : y ≤ 1)
     (step : PowerData a b x y) : Tree seed r0 b y
 | turn {a b x y : ℝ} (p : Tree seed r0 a x) (hx : 0 ≤ x) (hy : 0 ≤ y)
     (ha : 0 < a) (hb : 0 < b) (step : Rotation a b x y) : Tree seed r0 b y
 | extend {a b x y u v r q : ℝ} (p : Tree seed r0 a x)
     (s : Tree seed r0 ((1+u)^2/(1+v)) r)
     (hr : 0 ≤ r) (hs : r ≤ 1/4) (hu : 0 ≤ u) (hv : 0 ≤ v)
     (one : v ≤ u) (two : v ≤ u^2) (ha : 0 < a) (hb : 0 < b)
     (hy : 0 ≤ y) (hq : 1 ≤ q)
     (step : log b ≤ q*(log a + log (1+u)))
     (bud : q*(log (ratio x) + log (1+r)) ≤ log (ratio y)) : Tree seed r0 b y

theorem rooted {seed r0 d r : ℝ} (h : Tree seed r0 d r)
    (start : seed ≤ ratio r0) : Derivation d r := by
  induction h with
  | init => exact .start start
  | push _ hx hy step ih => exact .time ih hx hy step
  | turn _ hx hy ha hb step ih => exact .turn ih hx hy ha hb step
  | extend _ _ hr hs hu hv h1 h2 ha hb hy hq step bud ih ir =>
    exact .side ih ir hr hs hu hv h1 h2 ha hb hy hq step bud

def UniformTrace (u : ℕ → Box 3 → ℝ) (m : ℝ) :=
  ∀ t ≥ 2, ∀ b, fits t b → u t b ≤ exp (-m)^t

theorem seed_trace (D r0 m : ℝ) (u v r : ℕ → Box 3 → ℝ)
    (start : D ≤ 543/10000) (cap : exp (543/10000) ≤ ratio r0)
    (tree : ∀ t ≥ 2, ∀ b, fits t b → Tree (exp D) r0 (defect (u t b) (v t b)) (r t b))
    (budget : ∀ t ≥ 2, ∀ b, fits t b → 0 ≤ r t b ∧ r t b ≤ 1/4 ∧ r t b ≤ exp (-m)^t)
    (spec : ∀ t ≥ 2, ∀ b, fits t b → ∃ x : ℕ → ℝ, Spectrum x (u t b) (v t b)) :
    UniformTrace u m := by
  intro t ht b hb
  obtain ⟨a,c,d⟩ := budget t ht b hb
  obtain ⟨x,h⟩ := spec t ht b hb
  obtain ⟨hu,hv,h1,h2⟩ := moment_bounds h
  have g := rooted (tree t ht b hb) ((Real.exp_le_exp.mpr start).trans cap)
  exact (purity a c hu hv h1 h2 (finite_table g)).trans d

/-- Abstract finite seed theorem. The spectral realization, the physical
    long-side bounds and the charged trace comparison are hypotheses. -/
theorem finite_trigger (D r0 s m C : ℝ) (u v r : ℕ → Box 3 → ℝ)
    (start : D ≤ 543/10000) (cap : exp (543/10000) ≤ ratio r0)
    (tree : ∀ t ≥ 2, ∀ b, fits t b → Tree (exp D) r0 (defect (u t b) (v t b)) (r t b))
    (budget : ∀ t ≥ 2, ∀ b, fits t b → 0 ≤ r t b ∧ r t b ≤ 1/4 ∧ r t b ≤ exp (-m)^t)
    (spec : ∀ t ≥ 2, ∀ b, fits t b → ∃ x : ℕ → ℝ, Spectrum x (u t b) (v t b))
    (hs : 0 < s) (hm : 0 < m) (hc : 0 < C)
    (z e n : ℕ → ℝ) (W : ℕ → ℕ → ℕ → ℝ) (L : ℕ → ℕ → ℝ) (tail : ℝ → ℝ)
    (hz : ∀ i, 0 ≤ z i) (he : ∀ i, 0 ≤ e i) (hn : ∀ i, 0 < n i)
    (hd : ∀ i, n (i+1) = 2*n i)
    (base : UniformTrace u m → 1000*z 0 ≤ exp (-s*(n 0)^2))
    (src : 100000*e 0 ≤ exp (-s*(n 0)^2)) (err : ∀ i, e (i+1) = e i ^ 4)
    (step : UniformTrace u m → ∀ i, z (i+1) ≤ 2*(98*z i+100*e i)^4)
    (div : Tendsto n atTop atTop)
    (conv : UniformTrace u m → ∀ R T, Tendsto (W R T) atTop (𝓝 (L R T)))
    (tr : ∀ R T, ∀ᶠ i in atTop, 0 ≤ W R T i ∧ W R T i ≤ (C*z i^((R:ℝ)/n i))^((T:ℝ)/n i))
    (pos : ∀ t, 0 ≤ tail t)
    (mom : UniformTrace u m → ∀ t : ℝ, exp (-m) < t → ∃ A : ℝ, ∀ k : ℕ,
          tail t*t^k ≤ A*exp (-m)^k) :
    UniformTrace u m ∧ (∃ σ : ℝ, 0 < σ ∧ ∀ R T, L R T ≤ exp (-σ*R*T)) ∧
    exp (-m) < 1 ∧ ∀ t : ℝ, exp (-m) < t → tail t = 0 := by
  have h := seed_trace D r0 m u v r start cap tree budget spec
  exact ⟨h,combined_limit z e n s m C W L tail hs hm hc hz he hn hd (base h) src err
    (step h) div (conv h) tr pos (mom h)⟩
end YM

namespace YM
/-- Each extra visit at a vertex costs at most 2/3, relative to 1/4 per visit. -/
theorem revisit_bound (w : ℕ → ℝ) (start : w 1 = 1/4) (hw : ∀ i, 0 ≤ w i)
    (step : ∀ i : ℕ, (4+2*(i:ℝ))*w (i+1) = w i) (n : ℕ) :
    w (n+1) ≤ (1/4)^(n+1) * (2/3)^n := by
  induction n with
  | zero => norm_num [start]
  | succ n ih =>
    rw [pow_succ _ (n+1),pow_succ (2/3:ℝ) n]
    have h := step (n+1)
    push_cast at h
    linarith [mul_nonneg (Nat.cast_nonneg (α:=ℝ) n) (hw (n+1+1))]

theorem two_blocks {a b d t x y : ℝ} (ha : a < t)
    (hb : b^2 ≤ (t-a)*(t-d)) :
    a*x^2 + 2*b*x*y + d*y^2 ≤ t*(x^2+y^2) := by
  apply le_of_mul_le_mul_left _ (sub_pos.mpr ha)
  linarith [sq_nonneg ((t-a)*x-b*y),mul_le_mul_of_nonneg_right hb (sq_nonneg y)]

theorem charge_from_trial {a p z : ℝ} (hp : 0 < p) (ha : 0 < a)
    (trial : p*(1-3*z) ≤ z*a) : p/(a+3*p) ≤ z := by
  rw [div_le_iff₀ (by positivity)]
  linarith

theorem sector_cost {a b k : ℝ} (ha : 0 < a) (hb : 0 < b)
    (ab : a ≤ k*b) (ba : b ≤ k*a) :
    |a-b|/(a+b) ≤ (k-1)/(k+1) := by
  have hk : 0 < k := pos_of_mul_pos_left (ha.trans_le ab) hb.le
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  rcases le_total a b with h|h
  · rw [abs_of_nonpos (by linarith : a-b ≤ 0)]
    linarith
  · rw [abs_of_nonneg (by linarith : 0 ≤ a-b)]
    linarith

end YM
namespace YM

theorem normalized_field {a b c d : ℝ} (hc : 0 < c) (hcd : c ≤ d)
    (moment : a-4*c ≤ b-4*d) (guard : b ≤ 2*d) :
    a/c^2 ≤ b/d^2 := by
  have hd := hc.trans_le hcd
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have w : 0 ≤ d^2-c^2 := by nlinarith
  linarith [mul_le_mul_of_nonneg_right moment (sq_nonneg d),
    mul_le_mul_of_nonneg_right guard w,mul_nonneg hd.le (sq_nonneg (d-c))]

theorem cycle_jensen {a b c x y : ℝ} (cost : a ≤ x^2) (next : b ≤ y^2)
    (localBound : 2*c ≤ a+b) : c ≤ (x^2+y^2)/2 := by
  linarith

theorem extra_rectangles {p u w t : ℝ} (hu : 0 ≤ u) (hp : u ≤ p)
    (cs : p^2 ≤ w)
    (trial : 1+384*u^4*(3*p)^2+768*u^6*(3*w)^2 ≤ t) :
    1+384*u^4*(3*u)^2+768*u^6*(3*u^2)^2 ≤ t := by
  have le : u^2 ≤ w := by nlinarith
  exact le_trans (add_le_add (add_le_add le_rfl (mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ (by positivity) (by linarith : 3*u ≤ 3*p) 2) (by positivity)))
    (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity)
    (by linarith : 3*u^2 ≤ 3*w) 2) (by positivity))) trial
end YM
