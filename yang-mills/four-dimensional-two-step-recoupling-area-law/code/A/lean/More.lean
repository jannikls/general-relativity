import Bridge
open Real Filter Topology
noncomputable section
namespace YM
set_option maxHeartbeats 800000
variable {k : ℕ}

theorem tail_closes (g : ℕ → ℝ) (M : ℕ) (hM : 2 ≤ M)
    (c : ℝ) (hc : 0 ≤ c)
    (step : ∀ n ≥ M, g n - c/(n:ℝ)^2 ≤ g (n+1)) (n : ℕ) (hn : M ≤ n) :
    g M - c/((M:ℝ)-1) ≤ g n - c/((n:ℝ)-1) := by
  induction n, hn using Nat.le_induction with
  | base => exact le_rfl
  | succ n hn ih =>
    have h := log_budget n (hM.trans hn) hc (step n hn)
    push_cast
    rw [add_sub_cancel_right]
    exact ih.trans h

theorem mass_of_schedule (r : ℕ → ℝ) (M : ℕ) (m c : ℝ)
    (hM : 2 ≤ M) (hc : 0 ≤ c) (hp : ∀ n ≥ 2, 0 < r n)
    (finite : ∀ n ≥ 2, n < M → m ≤ -log (r n)/n)
    (budget : m ≤ -log (r M)/M - c/((M:ℝ)-1))
    (step : ∀ n ≥ M, -log (r n)/n - c/(n:ℝ)^2 ≤ -log (r (n+1))/((n+1:ℕ):ℝ))
    (n : ℕ) (hn : 2 ≤ n) : r n ≤ exp (-m)^n := by
  have hn' : 0 < (n:ℝ) := by exact_mod_cast (by omega : 0 < n)
  have he : m ≤ -log (r n)/n := by
    rcases lt_or_ge n M with h | h
    · exact finite n hn h
    · have h' := tail_closes (fun j => -log (r j)/j) M hM c hc step n h
      have h2 : (2:ℝ) ≤ n := by exact_mod_cast hn
      exact (budget.trans h').trans (sub_le_self _ (div_nonneg hc (by linarith)))
  rw [le_div_iff₀ hn'] at he
  rw [← Real.exp_natCast_mul, ← log_le_iff_le_exp (hp n hn)]
  linarith

theorem from_vacuum {E : Box k → ℂ} {M q : ℝ} {a N : ℕ}
    (hM : 0 ≤ M) (hq : 0 < q) (hl : q < 1) (ha : 2*a+4 ≤ N)
    (bound : ∀ v i, N < v i → (∀ j, N ≤ v j ∧ v j ≤ v i) →
      ∃ z : ℂ, ‖E v-z‖ ≤ 2*M*q^(v i-a) ∧
        ‖E (Function.update v i (v i - 1))-z‖ ≤ 2*M*q^(v i-1-a)) :
    ∃ z : ℂ, ∀ B : ℕ → Box k, (∀ n, ∀ᶠ j in atTop, ∀ i, n ≤ B j i) →
      Tendsto (fun j => E (B j)) atTop (𝓝 z) := by
  have hp : 0 < 1-q := by linarith
  apply periodic_limit E (N := N) (C := 4*M/q^a/(1-q)) hq.le hl (by positivity)
  intro v i h hi
  obtain ⟨z,h1,h2⟩ := bound v i h hi
  have h3 := one_side hM (pow_le_pow_of_le_one hq.le hl.le
    (by omega : v i-1-a ≤ v i-a)) h1 h2
  rw [div_mul_cancel₀ _ hp.ne', pow_sub₀ _ hq.ne' (by omega : a ≤ v i - 1)] at *
  convert h3 using 1
  ring

theorem clustering (A B P : Box k → ℂ) (a b p : ℂ) (m M N : ℝ) (t : ℕ)
    (hA : ∀ X : ℕ → Box k, (∀ n, ∀ᶠ j in atTop, ∀ i, n ≤ X j i) →
      Tendsto (fun j => A (X j)) atTop (𝓝 a))
    (hB : ∀ X : ℕ → Box k, (∀ n, ∀ᶠ j in atTop, ∀ i, n ≤ X j i) →
      Tendsto (fun j => B (X j)) atTop (𝓝 b))
    (hP : ∀ X : ℕ → Box k, (∀ n, ∀ᶠ j in atTop, ∀ i, n ≤ X j i) →
      Tendsto (fun j => P (X j)) atTop (𝓝 p))
    (e : ℕ → ℝ) (he : Tendsto e atTop (𝓝 0))
    (hc : ∀ᶠ j in atTop, ∃ f x y z : ℂ, P (fun _ => j) - f = x+y+z ∧
      ‖x‖ ≤ M*N*exp (-m)^t ∧ ‖y‖ ≤ M*N*e j ∧ ‖z‖ ≤ M*N*exp (-m)^t*e j ∧
      ‖f-A (fun _ => j)*B (fun _ => j)‖ ≤ M*N*e j) :
    ‖p-a*b‖ ≤ M*N*exp (-(t:ℝ)*m) := by
  let X (j : ℕ) : Box k := fun _ => j
  have hX : ∀ n, ∀ᶠ j in atTop, ∀ i, n ≤ X j i := by
    intro n
    filter_upwards [eventually_ge_atTop n] with j hj
    exact fun _ => hj
  apply decay (hA X hX) (hB X hX) (hP X hX)
    (err := fun j => M*N*(e j+exp (-m)^t*e j+e j))
  · simpa using ((he.add (he.const_mul (exp (-m)^t))).add he).const_mul (M*N)
  · filter_upwards [hc] with j hj
    obtain ⟨_,_,_,_,eq,x,y,z,f⟩ := hj
    exact thermal eq x y z f

theorem smooth_finite {ι : Type} (s : Finset ι) (k : ι → ι → ℝ) (a : ι → ℝ)
    (hk : ∀ i j, 0 ≤ k i j) (hs : ∀ i j, k i j = k j i) :
    (∑ i ∈ s, ∑ j ∈ s, k i j*a i*a j) ≤ ∑ i ∈ s, ∑ j ∈ s, k i j*a i^2 := by
  have h := Finset.sum_le_sum (s := s) (fun i _ =>
    Finset.sum_le_sum (s := s) (fun j _ => tail_amgm (a := a i) (b := a j) (hk i j)))
  have eq : (∑ i ∈ s, ∑ j ∈ s, k i j*a j^2) = ∑ i ∈ s, ∑ j ∈ s, k i j*a i^2 := by
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by rw [hs]
  simp only [Finset.sum_add_distrib, mul_assoc, ← Finset.mul_sum] at h
  simp only [mul_assoc] at eq ⊢
  linarith
end YM
