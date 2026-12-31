import Spectrum
open Real Filter Topology
noncomputable section
namespace YM
set_option maxHeartbeats 2000000
variable {ι : Type}

/-- Read the two traces along the side being extended. -/
theorem arbitrary_side {A B C D u q : ℝ} (ha : 0 < A) (hb : 0 < B)
    (hc : 0 < C) (_hd : 0 < D) (hu : 0 ≤ u)
    (up : C ≤ A ^ q) (low : (B/(1+u)) ^ q ≤ D) :
    2 * log C - log D ≤ q * ((2 * log A - log B) + log (1+u)) := by
  have p := log_le_log hc up
  rw [log_rpow ha] at p
  have r : 0 < B/(1+u) := by positivity
  have v := log_le_log (Real.rpow_pos_of_pos r q) low
  rw [log_rpow r, log_div hb.ne' (by positivity)] at v
  linarith

/-- Each child proof must predate the use of its bound. The constructor
    for arbitrary sides requires both the old slice and the rotated slice. -/
inductive Derivation : ℝ → ℝ → Prop
  | start {d r : ℝ} (h : d ≤ ratio r) : Derivation d r
  | time {a b x y : ℝ} (p : Derivation a x) (hx : 0 ≤ x) (hy : y ≤ 1)
      (step : PowerData a b x y) : Derivation b y
  | turn {a b x y : ℝ} (p : Derivation a x) (hx : 0 ≤ x) (hy : 0 ≤ y)
      (ha : 0 < a) (hb : 0 < b) (step : Rotation a b x y) : Derivation b y
  | side {a b x y u v r q : ℝ} (p : Derivation a x)
      (s : Derivation ((1+u)^2/(1+v)) r)
      (hr : 0 ≤ r) (hs : r ≤ 1/4) (hu : 0 ≤ u) (hv : 0 ≤ v)
      (one : v ≤ u) (two : v ≤ u^2) (ha : 0 < a) (hb : 0 < b)
      (hy : 0 ≤ y) (hq : 1 ≤ q)
      (step : log b ≤ q*(log a + log (1+u)))
      (bud : q*(log (ratio x) + log (1+r)) ≤ log (ratio y)) : Derivation b y

theorem finite_table {d r : ℝ} (h : Derivation d r) : d ≤ ratio r := by
  induction h with
  | start a => exact a
  | time _ hx hy step ih => exact power_bound hx hy step ih
  | turn _ hx hy ha hb step ih => exact rotate_bound hx hy ha hb step ih
  | side _ _ hr hs hu hv one two ha hb hy hq step bud ih ir =>
    apply (log_le_log_iff hb (by unfold ratio; positivity)).mp
    exact step.trans ((mul_le_mul_of_nonneg_left (add_le_add (log_le_log ha ih)
      (log_le_log (by positivity) (add_le_add_right (purity hr hs hu hv one two ir) 1)))
      (by linarith)).trans bud)

theorem table_mass {x : ι → ℝ} {u v r m : ℝ} {n : ℕ} (hn : 2 ≤ n)
    (mom : Spectrum x u v) (der : Derivation ((1+u)^2/(1+v)) r)
    (hr : 0 ≤ r) (hc : r ≤ 1/4) (rate : r ≤ exp (-m)^n)
    {a : ℝ} (ha : 0 ≤ a) (mode : a^n ≤ u) : a ≤ exp (-m) ∧ u ≤ exp (-m)^n := by
  obtain ⟨hu,hv,h1,h2⟩ := moment_bounds mom
  have he := (purity hr hc hu hv h1 h2 (finite_table der)).trans rate
  exact ⟨spectral_gap hn ha mode he, he⟩

theorem height_four {lam a b c x y w : ℝ} (conv : 7*b ≤ 6*a+c)
    (dom : a ≤ lam+x) (hy : 0 ≤ y) :
    8*lam+w-c ≤ 7*(2*lam+y-b)+6*x+w := by linarith

theorem sector_double {x : ι → ℝ} {a b : ℝ} (hx : ∀ i, 0 ≤ x i)
    (h : HasSum x a) (g : HasSum (fun i => x i ^ 2) b) : b ≤ a^2 := by
  rw [sq]
  refine hasSum_le ?_ g (h.mul_right a)
  intro i
  simp only [sq]
  exact mul_le_mul_of_nonneg_left (le_hasSum h i (fun j _ => hx j)) (hx i)

theorem flux_three {p q a b : ℝ} (conj : p = q) (ha : a ≤ p^2) (hb : b ≤ q^2) :
    a+b ≤ (p+q)^2/2 := by subst q; linarith

theorem width_twice {x y z c u v : ℝ} (hc : 0 ≤ c) (hy : 0 ≤ y)
    (first : y ≤ c*x^2*exp (2*u)) (second : z ≤ c*y^2*exp (2*v)) :
    z ≤ c^3*x^4*exp (4*u+2*v) := by
  have hp := mul_le_mul_of_nonneg_right
    (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hy first 2) hc) (exp_pos (2*v)).le
  apply (second.trans hp).trans
  rw [exp_add, show (4:ℝ)*u=↑(2:ℕ)*(2*u) by push_cast; ring, exp_natCast_mul]
  exact le_of_eq (by ring)

theorem gamma_sum (g x : ℕ → ℝ)
    (step : ∀ k, g k ≤ x k + g (k+1))
    (lim : Tendsto g atTop (𝓝 0)) {S : ℝ} (sum : HasSum x S) : g 0 ≤ S := by
  have p (n : ℕ) : g 0 ≤ (∑ i ∈ Finset.range n, x i) + g n := by
    induction n with
    | zero => simp
    | succ n ih => rw [Finset.sum_range_succ]; linarith [step n]
  have e : g 0 ≤ S + 0 := le_of_tendsto_of_tendsto tendsto_const_nhds
    (sum.tendsto_sum_nat.add lim) (Filter.Eventually.of_forall p)
  simpa using e

theorem long_side {w n a b x y S : ℝ} (hw : 0 ≤ w) (hn : 0 ≤ n) (hb : 0 ≤ b)
    (rot : x = w*a-n*b+y) (h : a ≤ S) : x ≤ w*S+y := by
  nlinarith [mul_nonneg hn hb, mul_le_mul_of_nonneg_left h hw]

end YM
