import Mathlib
open Real Filter Topology Set
namespace Tower

noncomputable def center (s d : ℝ) (n : ℕ) := (n * π + d) / s
noncomputable def law (s d : ℝ) (n : ℕ) := exp (-center s d n) / 2

theorem center_top (s d : ℝ) (hs : 0 < s) :
    Tendsto (center s d) atTop atTop := by
  refine tendsto_atTop.2 fun b => ?_
  obtain ⟨N,hn⟩ := exists_nat_gt ((b*s-d)/π)
  filter_upwards [eventually_ge_atTop N] with n h
  have hn' : (b*s-d)/π < n := hn.trans_le (by exact_mod_cast h)
  unfold center
  rw [le_div_iff₀ hs]
  linarith [(div_lt_iff₀ pi_pos).mp hn']

theorem ratio (s d : ℝ) (n : ℕ) :
    law s d (n+1) = exp (-π/s) * law s d n := by
  unfold law center
  rw [← mul_div_assoc, ← exp_add]
  push_cast
  ring_nf

theorem decay (s d : ℝ) (hs : 0 < s) :
    Tendsto (law s d) atTop (𝓝 0) := by
  have u : Tendsto (fun n => -center s d n) atTop atBot := by
    refine tendsto_atBot.2 fun b => ?_
    filter_upwards [(center_top s d hs).eventually (eventually_ge_atTop (-b))] with n hn
    linarith
  have h := (Real.tendsto_exp_atBot.comp u).div_const 2
  change Tendsto (fun n => exp (-center s d n) / 2) atTop (𝓝 0)
  simpa [Function.comp_def] using h

theorem finite_cut (s d c : ℝ) (hs : 0 < s) (hc : 0 < c) :
    {n : ℕ | c ≤ law s d n}.Finite := by
  obtain ⟨N,h⟩ := eventually_atTop.1 ((decay s d hs).eventually (gt_mem_nhds hc))
  refine (Set.finite_lt_nat N).subset ?_
  intro n hn
  by_contra ht
  exact not_lt.mpr hn (h n (le_of_not_gt ht))

-- The phase remainder can be arbitrary on every bounded initial segment.
theorem crossing (s d : ℝ) (hs : 0 < s) (g : ℝ → ℝ) (hg : Continuous g)
    (n : ℕ) (u : ℝ) (hu : 0 < u)
    (hl : |g (center s d n - u)| < s*u)
    (hr : |g (center s d n + u)| < s*u) :
    ∃ x ∈ Icc (center s d n - u) (center s d n + u), s*x - d + g x = n*π := by
  have he : s * center s d n = n*π+d := by unfold center; field_simp
  have hc : ContinuousOn (fun x => s*x-d+g x) (Icc (center s d n-u) (center s d n+u)) := by fun_prop
  apply intermediate_value_Icc (by linarith) hc
  constructor
  · linarith [(abs_lt.mp hl).2]
  · linarith [(abs_lt.mp hr).1]

theorem accumulation (s d : ℝ) (hs : 0 < s) (g : ℝ → ℝ) (hg : Continuous g)
    (h0 : Tendsto g atTop (𝓝 0)) :
    ∃ x : ℕ → ℝ, Tendsto x atTop atTop ∧
      (∀ᶠ n in atTop, s*x n - d + g (x n) = n*π) ∧
      Tendsto (fun n => x n - center s d n) atTop (𝓝 0) := by
  have h := h0.abs.eventually (gt_mem_nhds (show |(0:ℝ)| < s*1 by simpa))
  have T (r : ℝ) : Tendsto (fun n => center s d n+r) atTop atTop := by
    refine tendsto_atTop.2 fun b => ?_
    filter_upwards [(center_top s d hs).eventually (eventually_ge_atTop (b-r))] with n hn
    linarith
  have hl := (T (-1)).eventually h
  have hr := (T 1).eventually h
  let P (n : ℕ) (y : ℝ) := y ∈ Icc (center s d n-1) (center s d n+1) ∧ s*y-d+g y=n*π
  have hev : ∀ᶠ n in atTop, ∃ y, P n y := by
    filter_upwards [hl, hr] with n a b
    exact crossing s d hs g hg n 1 one_pos (by simpa [sub_eq_add_neg] using a) b
  classical
  let x (n : ℕ) := if h : ∃ y, P n y then Classical.choose h else 0
  have hx : ∀ᶠ n in atTop, P n (x n) := by
    filter_upwards [hev] with n hn
    simp only [x, dite_eq_left hn]
    exact Classical.choose_spec hn
  have xt : Tendsto x atTop atTop := by
    refine tendsto_atTop.2 fun b => ?_
    filter_upwards [hx,(T (-1)).eventually (eventually_ge_atTop b)] with n hn hb
    linarith [hn.1.1]
  refine ⟨x,xt,hx.mono (fun _ hn => hn.2),?_⟩
  have t := ((h0.comp xt).neg.div_const s)
  rw [neg_zero,zero_div] at t
  apply t.congr'
  filter_upwards [hx] with n hn
  simp only [Function.comp_apply,center]
  field_simp
  linarith [hn.2]

theorem infinite_roots (s d : ℝ) (hs : 0 < s) (g : ℝ → ℝ) (hg : Continuous g)
    (h0 : Tendsto g atTop (𝓝 0)) :
    {y : ℝ | ∃ n : ℕ, s*y - d + g y = n*π}.Infinite := by
  obtain ⟨x,t,h,_⟩ := accumulation s d hs g hg h0
  intro fin
  obtain ⟨M,hM⟩ := fin.bddAbove
  obtain ⟨n,hn,hm⟩ := (h.and (t.eventually (eventually_gt_atTop M))).exists
  exact (not_le_of_gt hm) (hM (show x n ∈ {y : ℝ | ∃ k : ℕ, s*y - d + g y = k*π} from ⟨n,hn⟩))

theorem true_ratio (s d : ℝ) (x : ℕ → ℝ)
    (h : Tendsto (fun n => x n - center s d n) atTop (𝓝 0)) :
    Tendsto (fun n => exp (-x (n+1)) / exp (-x n)) atTop (𝓝 (exp (-π/s))) := by
  have t := Real.continuous_exp.continuousAt.tendsto.comp ((h.sub (h.comp (tendsto_add_atTop_nat 1))).add_const (-π/s))
  simp only [sub_zero,zero_add] at t
  apply t.congr
  intro n
  simp only [Function.comp_apply,center]
  rw [← exp_sub]
  push_cast
  ring_nf

theorem first_order (s : ℝ) :
    (6:ℝ)*(-4) - 2*(-2*(25/4+s^2)) = 4*(s^2+1/4) ∧ 0 < 4*(s^2+1/4) := by
  constructor
  · ring
  · positivity

theorem matsubara (k : ℤ) (hk : k ≠ 0) :
    ({k,-k} : Finset ℤ).card = 2 := by
  have h : k ≠ -k := by omega
  simp [h]

theorem multiplicity (k : ℕ) :
    (Finset.Icc (-(k:ℤ)) k).card = 1+2*k := by
  rw [Int.card_Icc]
  omega

theorem static_jump (z : ℂ) (hz : z = Complex.I ∨ z = -Complex.I) (n : ℕ) :
    z^(n+1) = z^n * z ∧ z^(n+2) = -z^n ∧ z^(n+4) = z^n := by
  have h2 : z^2 = -1 := by rcases hz with h|h <;> rw [h] <;> simp
  have h4 : z^4 = 1 := by rw [show (4:ℕ)=2*2 from rfl,pow_mul,h2]; norm_num
  rw [pow_succ, pow_add, pow_add, h2, h4]
  simp

theorem signed_jump (p q : ℤ) :
    ((p+1)-q)-(p-q) = 1 ∧ ((p+1)-(q+1))-(p-q)=0 ∧ (p-(q-1))-(p-q)=1 := by
  omega

theorem product_sign (x m : ℝ) (hm : 0 < m) :
    x*(x+m) < 0 ↔ -m < x ∧ x < 0 := by
  constructor
  · intro h
    rcases mul_neg_iff.mp h with ⟨a,b⟩|⟨a,b⟩ <;> constructor <;> linarith
  · rintro ⟨a,b⟩
    exact mul_neg_of_neg_of_pos b (by linarith)
end Tower
