import Mathlib
open Finset Metric Filter Topology
namespace YM

theorem areaOrDistance (Z : ℂ → ℂ) (r K : ℝ) (nz : ∀ z ∈ closedBall (0 : ℂ) r, Z z ≠ 0)
    (hr : 1 < r) (d : ℕ) (f p : ℂ → ℂ)
    (reg : DiffContOnCl ℂ p (ball 0 r))
    (den : DiffContOnCl ℂ Z (ball 0 r))
    (factor : ∀ z, f z * Z z = z^d * p z)
    (boundary : ∀ z ∈ sphere (0 : ℂ) r, ‖f z‖ ≤ K) :
    ‖f 1‖ * r^d ≤ K := by
  let h := fun z => p z / Z z
  have hd : DiffContOnCl ℂ h (ball 0 r) :=
    ⟨reg.1.div den.1 (fun z hz => nz z (ball_subset_closedBall hz)), reg.2.div den.2 (fun z hz => nz z (closure_ball_subset_closedBall hz))⟩
  have he (z : ℂ) (hz : z ∈ closedBall (0 : ℂ) r) : ‖f z‖ = ‖z‖^d * ‖h z‖ := by
    have e : f z = z^d * h z := by
      unfold h
      rw [← mul_div_assoc]
      exact (eq_div_iff (nz z hz)).mpr (factor z)
    rw [e,norm_mul,norm_pow]
  have hp : 0 < r := by linarith
  have hb : ∀ z ∈ frontier (ball (0 : ℂ) r), ‖h z‖ ≤ K / r^d := by
    rw [frontier_ball (0 : ℂ) (ne_of_gt hp)]
    intro z hz
    have a := boundary z hz
    rw [he z (sphere_subset_closedBall hz), show ‖z‖ = r by simpa [mem_sphere] using hz, mul_comm] at a
    exact (le_div_iff₀ (pow_pos hp d)).mpr a
  have hz : (1 : ℂ) ∈ closure (ball (0 : ℂ) r) :=
    subset_closure (by simpa [mem_ball] using hr)
  have hm := Complex.norm_le_of_forall_mem_frontier_norm_le (isBounded_ball) hd hb hz
  rw [he 1 (closure_ball_subset_closedBall hz), norm_one, one_pow, one_mul]
  exact (le_div_iff₀ (pow_pos hp d)).mp hm

theorem transfer (r C x : ℝ) (hr : 1 < r)
    (decay : ∀ n : ℕ, x^n * r^n ≤ C) : x ≤ 1 / r := by
  have hr0 : 0 < r := by linarith
  apply (le_div_iff₀ hr0).mpr
  by_contra! h
  obtain ⟨n, hn⟩ := pow_unbounded_of_one_lt C h
  rw [mul_pow] at hn
  exact (not_lt_of_ge (decay n)) hn

theorem expUpper (x : ℝ) (h : 0 ≤ x) (h' : x ≤ 1) :
    Real.exp x ≤ 1 + x + x^2/2 + x^3/6 + x^4*5/96 := by
  have a := Real.exp_bound (by rw [abs_of_nonneg h]; exact h') (show 0 < 4 by decide)
  rw [abs_of_nonneg h] at a
  norm_num [Finset.sum_range_succ, Nat.factorial] at a
  linarith [(abs_le.mp a).2]

theorem pathContraction {α : Type} (T : (α → ℝ) → (α → ℝ))
    (mon : ∀ f g, (∀ i, f i ≤ g i) → ∀ i, T f i ≤ T g i)
    (lin : ∀ (c : ℝ), 0 ≤ c → ∀ f i, T (fun j => c * f j) i = c * T f i)
    (v : α → ℝ) (r : ℝ) (hr : 0 ≤ r)
    (h : ∀ i, T v i ≤ r * v i) (n : ℕ) (i : α) :
    T^[n] v i ≤ r^n * v i := by
  induction n generalizing i with
  | zero => simp
  | succ n ih =>
    rw [Function.iterate_succ_apply']
    refine (mon _ _ ih i).trans ?_
    rw [lin _ (pow_nonneg hr n), pow_succ, mul_assoc]
    exact mul_le_mul_of_nonneg_left (h i) (pow_nonneg hr n)

theorem pinchedRow {α β : Type} (sectors : Finset α) (actions : Finset β)
    (p : α → ℝ) (t : α → β → ℝ) (f : β → ℝ) (C : ℝ)
    (hc : 0 ≤ C) (h : ∀ i ∈ sectors, 0 ≤ p i)
    (hp : ∑ i ∈ sectors, p i ≤ 1)
    (row : ∀ i ∈ sectors, ∑ j ∈ actions, t i j * f j ≤ C) :
    ∑ i ∈ sectors, p i * ∑ j ∈ actions, t i j * f j ≤ C := by
  calc
    _ ≤ ∑ i ∈ sectors, p i * C := by
      exact Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (row i hi) (h i hi)
    _ = (∑ i ∈ sectors, p i) * C := by rw [Finset.sum_mul]
    _ ≤ C := by simpa using mul_le_mul_of_nonneg_right hp hc

/-- The non-arithmetic hypotheses are a family of normalized polymer
    decompositions and the order and boundary estimates for an insertion. -/
structure Insertion (r K : ℝ) (d : ℕ) where
  Z : ℂ → ℂ
  nz : ∀ z ∈ closedBall (0 : ℂ) r, Z z ≠ 0
  f : ℂ → ℂ
  p : ℂ → ℂ
  reg : DiffContOnCl ℂ p (ball 0 r)
  den : DiffContOnCl ℂ Z (ball 0 r)
  factor : ∀ z, f z * Z z = z^d * p z
  boundary : ∀ z ∈ sphere (0 : ℂ) r, ‖f z‖ ≤ K

theorem clusterConsequences (r K C x : ℝ) (hr : 1 < r)
    (A : ℕ) (loop : Insertion r K A)
    (corr : ∀ n : ℕ, Insertion r C n)
    (eigen : ∀ n : ℕ, ‖(corr n).f 1‖ = x^n) :
    0 < Real.log r ∧ ‖loop.f 1‖ ≤ K * Real.exp (-(A : ℝ) * Real.log r) ∧
      x ≤ Real.exp (-Real.log r) := by
  have hp : 0 < r := by linarith
  refine ⟨Real.log_pos hr, ?_, ?_⟩
  · have H := areaOrDistance loop.Z r K loop.nz hr A loop.f loop.p loop.reg
      loop.den loop.factor loop.boundary
    rw [neg_mul, Real.exp_neg, Real.exp_natCast_mul, Real.exp_log hp, ← div_eq_mul_inv]
    exact (le_div_iff₀ (pow_pos hp A)).mpr H
  · rw [Real.exp_neg, Real.exp_log hp, ← one_div]
    apply transfer r C x hr
    intro n
    have H := areaOrDistance (corr n).Z r C (corr n).nz hr n (corr n).f (corr n).p
      (corr n).reg (corr n).den (corr n).factor (corr n).boundary
    rw [eigen] at H
    exact H

-- Dynkin labels. One column for each allowed Young diagram move.
def fwd (p q : ℕ) : Finset (ℕ × ℕ) :=
  {(p+1,q)} ∪ (if p = 0 then ∅ else {(p-1,q+1)}) ∪
    (if q = 0 then ∅ else {(p,q-1)})

def bwd (p q : ℕ) : Finset (ℕ × ℕ) :=
  {(p,q+1)} ∪ (if q = 0 then ∅ else {(p+1,q-1)}) ∪
    (if p = 0 then ∅ else {(p-1,q)})

theorem fusion :
    fwd 1 0 = {(0,1),(2,0)} ∧ bwd 1 0 = {(0,0),(1,1)} ∧
    bwd 0 1 = {(1,0),(0,2)} ∧ fwd 0 1 = {(0,0),(1,1)} := by
  decide

theorem noSinglet (p q : ℕ) (h : 2 ≤ p+q) :
    (0,0) ∉ fwd p q ∪ bwd p q := by
  simp only [fwd, bwd, mem_union, mem_singleton, Prod.mk.injEq]
  split_ifs <;> simp <;> omega

theorem triality (p q r s : ℕ) (h : (r,s) ∈ fwd p q) :
    (r+2*s)%3 = (p+2*q+1)%3 := by
  simp only [fwd, mem_union, mem_singleton, Prod.mk.injEq] at h
  split_ifs at h <;> simp at h <;> omega

theorem chargeLoss (j a h f : ℕ) (d : j ≤ 3) (z : a+h+f = j) :
    a + h ≤ 3 ∧ a + h + f = j := by omega

theorem queueBudget (u x : ℝ) (hx : x ≤ 2*u)
    (hu' : u ≤ 26/1000) :
    Real.exp (-2*u) * Real.exp x ≤ 1 ∧ Real.exp (3*u) - 1 < 82/1000 := by
  constructor
  · rw [← Real.exp_add, Real.exp_le_one_iff]
    linarith
  · have H := Real.exp_le_exp.mpr (show 3*u ≤ 78/1000 by linarith)
    linarith [expUpper (78/1000) (by norm_num) (by norm_num)]

theorem repairSeries (S J B N R : ℝ) (h : S < 1)
    (hR : R ≤ B + S * R) (n : 0 ≤ N) :
    J + N * R ≤ J + N * (B / (1 - S)) := by
  apply add_le_add_right
  apply mul_le_mul_of_nonneg_left _ n
  apply (le_div_iff₀ (by linarith : 0 < 1-S)).mpr
  linarith

theorem overlap (i j : ℕ) (hi : 1 ≤ i) (hj : 1 ≤ j) :
    (218:ℝ)/(100*(i+2:ℝ)) * (218/(100*(j+2:ℝ))) ≤ (218/300:ℝ)^2 := by
  have a : (1:ℝ) ≤ i := by exact_mod_cast hi
  have b : (1:ℝ) ≤ j := by exact_mod_cast hj
  rw [sq]
  exact mul_le_mul (by gcongr; linarith) (by gcongr; linarith) (by positivity) (by positivity)

theorem schur {ι : Type} [Fintype ι] (A : ι → ι → ℝ) (q : ℝ) (hq : 0 ≤ q)
    (pos : ∀ i j, 0 ≤ A i j) (sym : ∀ i j, A i j = A j i)
    (row : ∀ i, ∑ j, A i j ≤ q) (x : ι → ℝ) :
    ∑ i, (∑ j, A i j * x j)^2 ≤ q^2 * ∑ j, x j ^ 2 := by
  have pt (i : ι) : (∑ j, A i j * x j)^2 ≤ q * ∑ j, A i j * x j^2 := by
    have c := sum_mul_sq_le_sq_mul_sq univ (fun j => Real.sqrt (A i j))
      (fun j => Real.sqrt (A i j) * x j)
    simp only [← mul_assoc, ← sq, mul_pow, Real.sq_sqrt (pos i _)] at c
    exact c.trans (mul_le_mul_of_nonneg_right (row i)
      (sum_nonneg fun j _ => mul_nonneg (pos i j) (sq_nonneg _)))
  refine (sum_le_sum (s := univ) (fun i _ => pt i)).trans ?_
  rw [← mul_sum, sum_comm, sq, mul_assoc]
  apply mul_le_mul_of_nonneg_left _ hq
  rw [mul_sum]
  apply sum_le_sum
  intro j _
  rw [← sum_mul]
  apply mul_le_mul_of_nonneg_right _ (sq_nonneg _)
  simpa only [sym j] using row j

theorem martingale {ι E : Type} [Fintype ι] [NormedAddCommGroup E] [NormedSpace ℝ E]
    (D : ι → E →ₗ[ℝ] E) (K : E →ₗ[ℝ] E) (A : ι → ι → ℝ) (q : ℝ)
    (hq : 0 ≤ q) (pos : ∀ i j, 0 ≤ A i j) (sym : ∀ i j, A i j = A j i)
    (row : ∀ i, ∑ j, A i j ≤ q)
    (dec : ∀ x, ∑ j, D j x = x) (orth : ∀ x, ∑ j, ‖D j x‖^2 = ‖x‖^2)
    (blocks : ∀ i j x, ‖D i (K (D j x))‖ ≤ A i j * ‖D j x‖)
    (x : E) : ‖K x‖ ≤ q * ‖x‖ := by
  have H (i : ι) : ‖D i (K x)‖ ≤ ∑ j, A i j * ‖D j x‖ := by
    calc
      _ = ‖∑ j, D i (K (D j x))‖ := by rw [← map_sum, ← map_sum, dec]
      _ ≤ _ := (norm_sum_le _ _).trans (sum_le_sum fun j _ => blocks i j x)
  apply le_of_sq_le_sq _ (by positivity)
  rw [mul_pow, ← orth x, ← orth (K x)]
  refine le_trans ?_ (schur A q hq pos sym row (fun j => ‖D j x‖))
  exact sum_le_sum fun i _ => pow_le_pow_left₀ (norm_nonneg _) (H i) _

theorem slabMass (q m : ℝ) (k : ℕ) (hk : 0 < k) (h : (Real.exp (-m))^k ≤ q) :
    -Real.log (q^2) / (2*k) ≤ m := by
  have p := pow_pos (Real.exp_pos (-m)) k
  have hh := Real.log_le_log p h
  rw [Real.log_pow, Real.log_exp] at hh
  rw [Real.log_pow]
  apply (div_le_iff₀ (by positivity : 0 < 2*(k:ℝ))).mpr
  push_cast
  linarith

theorem physical (b m : ℕ → ℝ) (g q : ℝ) (hg : 0 < g) (hq : 0 < q)
    (hs : q < 1) (hb : Tendsto b atTop atTop)
    (H : ∀ᶠ i in atTop, (Real.exp (-(m i)))^⌈b i⌉₊ ≤ q) :
    ((-g * Real.log (q^2) / 8 : ℝ) : EReal) ≤
      liminf (fun i => ((m i / (4 / (b i * g)) : ℝ) : EReal)) atTop := by
  let c := -g * Real.log (q^2) / 8
  have cp : 0 ≤ c := by
    have he := Real.log_nonpos (sq_nonneg q) (show q^2 ≤ 1 by nlinarith)
    unfold c
    exact div_nonneg (mul_nonneg_of_nonpos_of_nonpos (by linarith) he) (by norm_num)
  have he : Tendsto (fun i => c / (1 + (b i)⁻¹)) atTop (𝓝 c) := by
    simpa [Pi.div_def, Function.comp_def] using (tendsto_const_nhds (x := c)).div
      ((tendsto_const_nhds (x := (1:ℝ))).add (tendsto_inv_atTop_zero.comp hb))
      (by norm_num : (1:ℝ)+0 ≠ 0)
  rw [← (EReal.tendsto_coe.mpr he).liminf_eq]
  refine liminf_le_liminf ?_
  filter_upwards [H, hb.eventually (eventually_gt_atTop 0)] with i hi bi
  apply EReal.coe_le_coe
  have hk : 0 < ⌈b i⌉₊ := Nat.ceil_pos.mpr bi
  have hm := slabMass q (m i) _ hk hi
  have hc := (Nat.ceil_lt_add_one bi.le).le
  have hin : c / (1 + (b i)⁻¹) ≤ c / ((⌈b i⌉₊ : ℝ) / b i) := by
    apply div_le_div_of_nonneg_left cp (by positivity)
    rw [div_le_iff₀ bi]
    field_simp
    linarith
  refine hin.trans ?_
  unfold c
  rw [le_div_iff₀ (by positivity : 0 < 4 / (b i * g))]
  convert hm using 1
  field_simp
  ring

theorem repairIteration (B S : ℝ) (hp : 0 ≤ B) (hs : 0 ≤ S) (ht : S < 1)
    (v : ℕ → ℝ) (h0 : v 0 = 0) (h : ∀ i, v (i+1) ≤ B + S * v i) (n : ℕ) :
    v n ≤ B / (1-S) := by
  have pos : 0 < 1-S := by linarith
  induction n with
  | zero => rw [h0]; exact div_nonneg hp pos.le
  | succ n ih =>
    refine (h n).trans ?_
    have aux := mul_le_mul_of_nonneg_left ih hs
    have e : B + S * (B / (1-S)) = B / (1-S) := by field_simp; ring
    linarith

theorem packetBudget (T J N : ℝ) (h : T ≤ 418217/1000000) (hn : 0 ≤ N)
    (b : 581783*J + 17614*N ≤ 581783*(3619/100000)) :
    J + N * ((17614/1000000)/(1-T)) ≤ 3619/100000 := by
  have x : (17614/1000000)/(1-T) ≤ (17614/581783 : ℝ) := by
    rw [div_le_iff₀ (by linarith : 0 < 1-T)]
    linarith
  linarith [mul_le_mul_of_nonneg_left x hn]

theorem closeTwo :
    (3169/10000 : ℝ) * (10002/10000) *
      Real.exp ((3619/100000+2911/100000)/2+451/100000) < 329/1000 := by
  linarith [expUpper ((3619/100000+2911/100000)/2+451/100000) (by norm_num) (by norm_num)]

theorem closeThree :
    (10005/10000 : ℝ) * Real.exp (524/10000) < 1055/1000 := by
  linarith [expUpper (524/10000) (by norm_num) (by norm_num)]

theorem softCost :
    (1302/100000 : ℝ) * Real.exp (3619/100000) / 3 < 451/100000 := by
  linarith [expUpper (3619/100000) (by norm_num) (by norm_num)]

theorem highRow {ι : Type} [Fintype ι] (A B tail v : ι → ℝ) (P : ℝ)
    (H : ∀ i, 2 * tail i ≤ A i + B i)
    (hv : ∀ i, 0 ≤ v i)
    (ha : ∑ i, A i * v i ≤ P) (hb : ∑ i, B i * v i ≤ P) :
    ∑ i, tail i * v i ≤ P := by
  have t : 2 * ∑ i, tail i * v i ≤ ∑ i, (A i + B i) * v i := by
    rw [mul_sum]
    apply sum_le_sum
    intro i _
    rw [← mul_assoc]
    exact mul_le_mul_of_nonneg_right (H i) (hv i)
  simp only [add_mul, sum_add_distrib] at t
  linarith

theorem finiteWave {α ι : Type} [Fintype ι] (w : α → ι → ℝ) (step : α → ι → α)
    (cap : α → ℝ) (cost : ℕ → α → ℝ)
    (zero : ∀ x, cost 0 x ≤ cap x)
    (pos : ∀ x i, 0 ≤ w x i)
    (recurrence : ∀ n x, cost (n+1) x ≤ ∑ i, w x i * cost n (step x i))
    (rows : ∀ x, ∑ i, w x i * cap (step x i) ≤ cap x)
    (n : ℕ) (x : α) : cost n x ≤ cap x := by
  induction n generalizing x with
  | zero => exact zero x
  | succ n ih =>
    refine (recurrence n x).trans (le_trans ?_ (rows x))
    exact sum_le_sum fun i _ => mul_le_mul_of_nonneg_left (ih _) (pos x i)

theorem repairCharge (D : ℝ) (hd : D ≤ 3105/100000) :
    D ≤ (2911/100000) * Real.exp (3619/100000 + 2911/100000) := by
  have t := Real.add_one_le_exp (3265/200000)
  have e : Real.exp (3619/100000+2911/100000) = Real.exp (3265/200000) ^ 4 := by
    rw [← Real.exp_natCast_mul]
    norm_num
  rw [e]
  linarith [pow_le_pow_left₀ (by norm_num) t 4]

theorem schurMass {ι E : Type} [Fintype ι] [NormedAddCommGroup E] [NormedSpace ℝ E]
    (D : ι → E →ₗ[ℝ] E) (K : E →ₗ[ℝ] E) (A : ι → ι → ℝ) (q m : ℝ)
    (k : ℕ) (hk : 0 < k) (hq : 0 ≤ q) (pos : ∀ i j, 0 ≤ A i j)
    (sym : ∀ i j, A i j = A j i) (row : ∀ i, ∑ j, A i j ≤ q)
    (dec : ∀ x, ∑ j, D j x = x) (orth : ∀ x, ∑ j, ‖D j x‖^2 = ‖x‖^2)
    (blocks : ∀ i j x, ‖D i (K (D j x))‖ ≤ A i j * ‖D j x‖)
    (x : E) (unit : ‖x‖ = 1) (ev : ‖K x‖ = Real.exp (-m)^k) :
    -Real.log (q^2) / (2*k) ≤ m := by
  have t := martingale D K A q hq pos sym row dec orth blocks x
  rw [ev, unit, mul_one] at t
  exact slabMass q m k hk t

end YM
