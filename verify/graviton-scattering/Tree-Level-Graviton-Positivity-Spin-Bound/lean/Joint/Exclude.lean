import Joint.Low
import Joint.High

noncomputable section
namespace QG.Grid
open MeasureTheory Set Real Filter
open scoped Topology
set_option linter.concreteInstances false
set_option maxHeartbeats 1500000

variable [MeasurableSpace Atom] {μ : Measure Atom} {W : ℝ}

def pot (n : ℕ) := 25115 * (root (cas (34+2*n)) + root (cas (35+n)))

omit [MeasurableSpace Atom] in
theorem pot_bound : pot 0 ≤ 12184 := by
  have ha : root (cas 34) ≤ 243/1000 := by
    apply le_of_pow_le_pow_left₀ (by decide : 5 ≠ 0) (by norm_num)
    rw [root_pow (by norm_num [cas])]
    norm_num [cas]
  have hb : root (cas 35) ≤ 240/1000 := by
    apply le_of_pow_le_pow_left₀ (by decide : 5 ≠ 0) (by norm_num)
    rw [root_pow (by norm_num [cas])]
    norm_num [cas]
  unfold pot
  simp only [mul_zero,Nat.add_zero]
  linarith only [ha,hb]

theorem high_budget (hc : CapData μ W) (hs : ∀ᵐ a ∂μ, Admiss a) (hi : Integrable F μ) (n : ℕ) :
    upto μ W n + pot n ≤ upto μ W 0 + pot 0 := by
  induction n with
  | zero => exact le_rfl
  | succ n ih =>
    have step (b : Bool) (j r : ℕ) (hj : 36 ≤ j) (hr : r = if b then 1 else 2) :
        slice μ W b j ≤ 25115 * (root (cas (j-r)) - root (cas j)) := by
      have hh : (r:ℝ) = 1 ∨ (r:ℝ) = 2 := by rw [hr]; split <;> simp
      have hl : r ≤ j := by rw [hr]; split <;> omega
      have h := root_step (j:ℝ) r (by exact_mod_cast hj) hh
      have hw : weight b j = (2*j+1) * (r:ℝ) := by rw [weight,hr]; split <;> simp
      apply (high hc hs hi b j hj).trans
      rw [hw]
      unfold cas
      rw [Nat.cast_sub hl]
      linarith only [h]
    have a := step false (ja (18+n)) 2 (by unfold ja; omega) rfl
    have b := step true (jb (32+n)) 1 (by unfold jb; omega) rfl
    rw [show ja (18+n)-2 = 34+2*n by unfold ja; omega,
        show ja (18+n) = 34+2*(n+1) by unfold ja; omega] at a
    rw [show jb (32+n)-1 = 35+n by unfold jb; omega,
        show jb (32+n) = 35+(n+1) by unfold jb; omega] at b
    apply le_trans _ ih
    unfold upto pot
    rw [← Nat.add_assoc,← Nat.add_assoc,Finset.sum_range_succ,Finset.sum_range_succ,
        show ja (18+n) = 34+2*(n+1) by unfold ja; omega,
        show jb (32+n) = 35+(n+1) by unfold jb; omega]
    linarith only [a,b]

def partialSum (n : ℕ) (a : Atom) :=
  (∑ i ∈ Finset.range (18+n), (part false (ja i)).indicator F a) +
  (∑ i ∈ Finset.range (32+n), (part true (jb i)).indicator F a)

omit [MeasurableSpace Atom] in
theorem part_exact (n : ℕ) (a : Atom) (ha : Admiss a) :
    partialSum n a =
      if a.B then (if a.J-4 < 32+n then F a else 0)
      else (if a.J/2 < 18+n then F a else 0) := by
  cases hb : a.B
  · have hj : a.J % 2 = 0 := by simpa [hb] using ha.1
    have e (i : ℕ) : a.J = ja i ↔ a.J/2 = i := by unfold ja; omega
    simp [partialSum,part,Set.indicator,hb,e]
  · have hj : 4 ≤ a.J := by simpa [hb] using ha.1
    have e (i : ℕ) : a.J = jb i ↔ a.J-4 = i := by unfold jb; omega
    simp [partialSum,part,Set.indicator,hb,e]

theorem budget (hc : CapData μ W) (hs : ∀ᵐ a ∂μ, Admiss a) (hi : Integrable F μ) :
    W * (∫ a, F a ∂μ) ≤ 18397 := by
  have limit : Tendsto (fun n => ∫ a, partialSum n a ∂μ) atTop (𝓝 (∫ a, F a ∂μ)) := by
    apply tendsto_integral_of_dominated_convergence (fun a => ‖F a‖) _ hi.norm
    · intro n
      filter_upwards [hs] with a ha
      rw [part_exact n a ha]
      split_ifs <;> simp
    · filter_upwards [hs] with a ha
      apply tendsto_nhds_of_eventually_eq
      filter_upwards [eventually_ge_atTop a.J] with n hn
      rw [part_exact n a ha]
      split_ifs <;> first | rfl | omega
    · intro n
      apply Integrable.aestronglyMeasurable
      apply Integrable.add
      · exact integrable_finsetSum (Finset.range (18+n)) fun i _ => hi.indicator (hc.see false (ja i))
      · exact integrable_finsetSum (Finset.range (32+n)) fun i _ => hi.indicator (hc.see true (jb i))
  apply le_of_tendsto (limit.const_mul W)
  filter_upwards with n
  have e : W * (∫ a, partialSum n a ∂μ) = upto μ W n := by
    have h (b : Bool) (k : ℕ → ℕ) (i : ℕ) :
        Integrable ((part b (k i)).indicator F) μ := hi.indicator (hc.see b (k i))
    unfold partialSum
    rw [integral_add (integrable_finsetSum _ fun i _ => h false ja i)
          (integrable_finsetSum _ fun i _ => h true jb i),
        integral_finsetSum _ (fun i _ => h false ja i),integral_finsetSum _ (fun i _ => h true jb i),
        mul_add,Finset.mul_sum,Finset.mul_sum]
    rfl
  rw [e]
  have hp : 0 ≤ pot n := by unfold pot root cas; positivity
  linarith only [hp, low_budget hc hs hi, high_budget hc hs hi n,pot_bound]

theorem residual {Q e₂ e₁₀ : ℝ}
    (hc : CapData μ W) (hs : ∀ᵐ a ∂μ, Admiss a)
    (hq : Mean μ angular Q) (h2 : Mean μ (row (diff 0 2)) e₂)
    (h10 : Mean μ (row (diff 0 10)) e₁₀) :
    W * Q ≤ 18397 + 1296 * W * e₂ + 200 * W * e₁₀ := by
  have h := (hq.sub (h2.scale 1296)).sub (h10.scale 200)
  have he := budget hc hs h.integrable
  have h : (∫ a, F a ∂μ) = Q - 1296*e₂ - 200*e₁₀ := h.value
  rw [h] at he
  linarith only [he]

theorem excludeGrid {κ N Q : ℝ} (hk : 1/2048 ≤ κ) (hn : 256 ≤ N)
    (hc : CapData μ W) (hs : ∀ᵐ a ∂μ, Admiss a)
    (hq : Mean μ angular Q) (h2 : Mean μ (row (diff 0 2)) 0)
    (h10 : Mean μ (row (diff 0 10)) 0)
    (hb : 2*Real.pi*κ*N^3 ≤ W*Q) : False := by
  have hp : (3:ℝ) ≤ Real.pi := Real.pi_gt_three.le
  have he : (2:ℝ)*3*(1/2048)*256^3 ≤ 2*Real.pi*κ*N^3 := by gcongr
  linarith only [he,hb,residual hc hs hq h2 h10]
end QG.Grid
