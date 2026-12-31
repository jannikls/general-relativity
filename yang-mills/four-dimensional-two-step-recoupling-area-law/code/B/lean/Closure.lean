import Area
open Real Filter Topology
noncomputable section
namespace YM
set_option maxHeartbeats 2000000

/-- The numerics supply one soundness assertion per cell. All boundaries
are closed. The function can be evaluated at any real coupling. -/
theorem grid_interval (stop cap start : ℕ) (g : List (ℕ × ℕ × ℕ)) (f : ℝ → ℝ)
    (ok : cover stop cap start g = true)
    (initial : f (start / (1000000 : ℝ)) ≤ cap / (1000000000000 : ℝ))
    (bounds : ∀ l r u : ℕ, (l,r,u) ∈ g →
      ∀ x ∈ Set.Icc (l / (1000000 : ℝ)) (r / (1000000 : ℝ)),
        f x ≤ u / (1000000000000 : ℝ)) :
    ∀ x ∈ Set.Icc (start / (1000000 : ℝ)) (stop / (1000000 : ℝ)),
      f x ≤ cap / (1000000000000 : ℝ) := by
  induction g generalizing start with
  | nil =>
    simp [cover] at ok
    subst start
    simpa using initial
  | cons a t ih =>
    obtain ⟨l,r,u⟩ := a
    simp [cover] at ok
    obtain ⟨⟨⟨h,lt⟩,le⟩,rest⟩ := ok
    subst l
    have left : ∀ x ∈ Set.Icc (start / (1000000 : ℝ)) (r / (1000000 : ℝ)),
        f x ≤ cap / (1000000000000 : ℝ) := by
      intro x hx
      exact (bounds start r u (by simp) x hx).trans
        (div_le_div_of_nonneg_right (by exact_mod_cast le) (by norm_num))
    apply cell_join f left
    apply ih r rest
    · exact left _ ⟨div_le_div_of_nonneg_right (by exact_mod_cast lt.le) (by norm_num),le_rfl⟩
    · intro l b v m
      exact bounds l b v (List.mem_cons_of_mem _ m)

/-- The weighted logarithmic cost of the height moves followed by both width moves. -/
theorem box_expansion {c a b r h x y z u v e w : ℝ}
    (hc : 0 ≤ c) (hy : 0 ≤ y) (hx : 0 ≤ x) (he : 0 ≤ e)
    (logarithm : a ≤ 2*x) (height : b ≤ 7*a+6*e+e)
    (wide : r ≤ (1+16/3)*e) (next : h ≤ 7*b+6*r+e)
    (flux : 0 ≤ w) (cost : w ≤ h)
    (one : y ≤ c*w^2*exp (2*u)) (two : z ≤ c*y^2*exp (2*v))
    (budget : c^3*exp (4*u+2*v) ≤ 2) :
    z ≤ 2*(98*x+100*e)^4 := by
  have hh := cost.trans (height_cost hx he logarithm height wide next)
  have hc' : 0 ≤ c^3*exp (4*u+2*v) := by positivity
  have pw := pow_le_pow_left₀ flux hh 4
  apply (width_twice hc hy one two).trans
  rw [mul_right_comm]
  exact mul_le_mul budget pw (by positivity) (by norm_num)

/-- A finite collection of tested scales and a uniform analytic remainder
give a rate valid at every scale. -/
theorem tail_rate (g : ℕ → ℝ) {c m : ℝ} {M : ℕ} (hm : 2 ≤ M)
    (hc : 0 ≤ c) (early : ∀ n : ℕ, 2 ≤ n → n ≤ M → m ≤ g n)
    (base : m + c/((M:ℝ)-1) ≤ g M)
    (step : ∀ n ≥ M, g n - c/(n:ℝ)^2 ≤ g (n+1)) :
    ∀ n ≥ 2, m ≤ g n := by
  intro n hn
  by_cases h : n ≤ M
  · exact early n hn h
  have sn : M ≤ n := by omega
  suffices a : m + c/((n:ℝ)-1) ≤ g n by
    have p : 0 < (n:ℝ)-1 := by apply sub_pos.mpr; exact_mod_cast (show 1 < n by omega)
    exact (le_add_of_nonneg_right (div_nonneg hc p.le)).trans a
  clear h hn
  induction n, sn using Nat.le_induction with
  | base => exact base
  | succ n le ih =>
    have p : (1:ℝ) < n := by exact_mod_cast (show 1 < n by omega)
    have pos : 0 < (n:ℝ)-1 := by linarith
    have dn : 0 < (n:ℝ) := by linarith
    have aux : c/(n:ℝ)^2 ≤ c/((n:ℝ)-1) - c/(n:ℝ) := by
      field_simp
      nlinarith
    rw [Nat.cast_succ, add_sub_cancel_right]
    linarith [step n le]

theorem combined_limit (z e n : ℕ → ℝ) (s m C : ℝ)
    (W : ℕ → ℕ → ℕ → ℝ) (L : ℕ → ℕ → ℝ) (tail : ℝ → ℝ)
    (hs : 0 < s) (hm : 0 < m) (hc : 0 < C)
    (hz : ∀ i, 0 ≤ z i) (he : ∀ i, 0 ≤ e i)
    (hn : ∀ i, 0 < n i) (hd : ∀ i, n (i+1) = 2*n i)
    (base : 1000*z 0 ≤ exp (-s*(n 0)^2)) (src : 100000*e 0 ≤ exp (-s*(n 0)^2))
    (err : ∀ i, e (i+1) = e i ^ 4)
    (step : ∀ i, z (i+1) ≤ 2*(98*z i+100*e i)^4)
    (div : Tendsto n atTop atTop)
    (conv : ∀ R T, Tendsto (W R T) atTop (𝓝 (L R T)))
    (tr : ∀ R T, ∀ᶠ i in atTop, 0 ≤ W R T i ∧ W R T i ≤ (C*z i^((R:ℝ)/n i))^((T:ℝ)/n i))
    (pos : ∀ t, 0 ≤ tail t)
    (mom : ∀ t : ℝ, exp (-m) < t → ∃ A : ℝ, ∀ k : ℕ, tail t*t^k ≤ A*exp (-m)^k) :
    (∃ σ : ℝ, 0 < σ ∧ ∀ R T, L R T ≤ exp (-σ*R*T)) ∧
    exp (-m) < 1 ∧ ∀ t : ℝ, exp (-m) < t → tail t = 0 := by
  apply positive_rates hs hm L _ tail pos mom
  intro R T
  exact (loop_limit z e n (W R T) s R T C (L R T) hz he hn hd (by positivity)
    (by positivity) hc base src err step (conv R T) div (tr R T)).2

end YM
