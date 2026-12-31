import Mathlib
open Real Filter Topology
noncomputable section
namespace YM
set_option maxHeartbeats 800000

/-- Exponential of the rank-two defect. -/
def ratio (r : ℝ) := (1+r)^2 / (1+r^2)

theorem ratio_mono {r s : ℝ} (hr : 0 ≤ r) (hrs : r ≤ s) (hs : s ≤ 1) :
    ratio r ≤ ratio s := by
  unfold ratio
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have h : r*s ≤ 1 := by nlinarith
  nlinarith [mul_nonneg (sub_nonneg.mpr hrs) (sub_nonneg.mpr h)]

theorem purity {u v r : ℝ} (hr : 0 ≤ r) (hc : r ≤ 1/4) (_hu : 0 ≤ u)
    (hv : 0 ≤ v) (hv1 : v ≤ u) (hv2 : v ≤ u^2)
    (h : (1+u)^2 / (1+v) ≤ ratio r) : u ≤ r := by
  have b := h.trans (ratio_mono hr hc (by norm_num))
  norm_num [ratio] at b
  rw [div_le_iff₀ (by positivity)] at b
  have hu1 : u ≤ 1 := by nlinarith
  unfold ratio at h
  rw [div_le_div_iff₀ (by positivity) (by positivity)] at h
  by_contra! hru
  have he : 0 < (u-r)*(1-r*u) := mul_pos (by linarith) (by nlinarith)
  nlinarith [mul_le_mul_of_nonneg_left hv2 (sq_nonneg (1+r))]

theorem common_sum {ι : Type} (s : Finset ι) (x y : ι → ℝ) (r C f : ℝ)
    (hf : 0 ≤ f) (hr : ∑ i ∈ s, x i ≤ r)
    (h : ∀ i ∈ s, x i ^ 2 - C*y i ≤ x i*f) (hc : r*f = C-1) :
    1 + ∑ i ∈ s, x i ^ 2 ≤ C * (1 + ∑ i ∈ s, y i) := by
  have t := Finset.sum_le_sum h
  rw [Finset.sum_sub_distrib, ← Finset.mul_sum, ← Finset.sum_mul] at t
  linarith [mul_le_mul_of_nonneg_right hr hf]

/-- Pair sum at the next time, divided by the excited second moment plus one. -/
theorem time_step {w w' v v' r a : ℝ} (ha : 0 ≤ a) (hr : 0 ≤ r)
    (hv : 0 ≤ v) (hv' : 0 ≤ v')
    (pairs : w' ≤ a*w) (common : (1+v)*(1+(a*r)^2) ≤ (1+r^2)*(1+v'))
    (h : 1 + w/(1+v) ≤ ratio r) :
    1 + w'/(1+v') ≤ ratio (a*r) := by
  have hw : w*(1+r^2) ≤ 2*r*(1+v) := by
    unfold ratio at h
    rw [← le_sub_iff_add_le', div_le_iff₀ (by positivity)] at h
    field_simp at h
    nlinarith
  have hh : w'*(1+(a*r)^2) ≤ 2*(a*r)*(1+v') := by
    apply le_of_mul_le_mul_right _ (show 0 < 1+r^2 by positivity)
    calc
      _ ≤ (a*w)*(1+(a*r)^2)*(1+r^2) := by gcongr
      _ = a * (1+(a*r)^2) * (w*(1+r^2)) := by ring
      _ ≤ a * (1+(a*r)^2) * (2*r*(1+v)) := by gcongr
      _ = 2*a*r*((1+v)*(1+(a*r)^2)) := by ring
      _ ≤ 2*a*r*((1+r^2)*(1+v')) := by gcongr
      _ = _ := by ring
  unfold ratio
  field_simp
  nlinarith

theorem transverse {F G L u v z r q : ℝ} (hq : 1 ≤ q)
    (rotation : F ≤ q*G) (normalization : G = L+u)
    (old : 2*u-v ≤ 2*log (1+r)-log (1+r^2))
    (moment : v ≤ log (1+r^2))
    (common : v-z ≤ log (1+r^2)-log (1+r^(2*q))) :
    2*F-(2*q*L+z) ≤ 2*q*log (1+r)-log (1+r^(2*q)) := by
  rw [normalization] at rotation
  nlinarith [mul_le_mul_of_nonneg_left old (show 0 ≤ q by linarith),
    mul_le_mul_of_nonneg_left moment (show 0 ≤ q-1 by linarith)]

theorem log_budget {g g' c : ℝ} (n : ℕ) (hn : 2 ≤ n) (hc : 0 ≤ c)
    (step : g - c/(n:ℝ)^2 ≤ g') :
    g - c/((n:ℝ)-1) ≤ g' - c/n := by
  have h : (2:ℝ) ≤ n := by exact_mod_cast hn
  have ht : 0 < (n:ℝ)-1 := by linarith
  have : c/(n:ℝ)^2+c/n ≤ c/((n:ℝ)-1) := by
    field_simp
    nlinarith
  linarith

abbrev Box (k : ℕ) := Fin k → ℕ
def fits {k} (n : ℕ) (v : Box k) := ∀ i, 4 ≤ v i ∧ v i ≤ 2*n

/-- Analytic input for a fixed beta. E is the exponential defect.
    r n j is the radius after allowing j sides to grow. -/
structure Window (k : ℕ) where
  E : ℕ → Box k → ℝ
  r : ℕ → ℕ → ℝ
  seed : E 2 (fun _ => 4) ≤ ratio (r 2 0)
  lift_side : ∀ n ≥ 2, ∀ j < k, ∀ v, fits (n+1) v → ∀ i,
    E n (Function.update v i (min (v i) (2*n))) ≤ ratio (r n j) →
    E n v ≤ ratio (r n (j+1))
  advance : ∀ n ≥ 2, ∀ v, fits (n+1) v →
    E n v ≤ ratio (r n k) → E (n+1) v ≤ ratio (r (n+1) 0)

variable {k : ℕ}
theorem grow (W : Window k) (n : ℕ) (hn : 2 ≤ n)
    (ih : ∀ v, fits n v → W.E n v ≤ ratio (W.r n 0))
    (s : Finset (Fin k)) (v : Box k) (hv : fits (n+1) v)
    (held : ∀ i, i ∉ s → v i ≤ 2*n) :
    W.E n v ≤ ratio (W.r n s.card) := by
  induction s using Finset.induction_on generalizing v with
  | empty => exact ih v (fun i => ⟨(hv i).1,held i (by simp)⟩)
  | @insert i s hi step =>
    rw [Finset.card_insert_of_notMem hi]
    have h := Finset.card_le_univ (insert i s)
    rw [Finset.card_insert_of_notMem hi, Fintype.card_fin] at h
    apply W.lift_side n hn s.card h v hv i
    apply step
    · intro j
      by_cases hj : j = i
      · subst j
        rw [Function.update_self]
        specialize hv i
        omega
      · rw [Function.update_of_ne hj]
        exact hv j
    · intro j hj
      by_cases he : j = i
      · subst j
        simp
      · rw [Function.update_of_ne he]
        exact held j (by simp [he,hj])

theorem all_boxes (W : Window k) (n : ℕ) (hn : 2 ≤ n)
    (v : Box k) (hv : fits n v) : W.E n v ≤ ratio (W.r n 0) := by
  induction n, hn using Nat.le_induction generalizing v with
  | base =>
    have h : v = fun _ => 4 := by funext i; specialize hv i; omega
    rw [h]
    exact W.seed
  | succ n hn ih =>
    apply W.advance n hn v hv
    simpa using grow W n hn ih Finset.univ v hv (by simp)

theorem trace_bound (W : Window k) {v : Box k} {n : ℕ} (hn : 2 ≤ n)
    (hv : fits n v) {u z m : ℝ} (hu : 0 ≤ u) (hz : 0 ≤ z)
    (h1 : z ≤ u) (h2 : z ≤ u^2) (trace : W.E n v = (1+u)^2/(1+z))
    (r0 : 0 ≤ W.r n 0) (rc : W.r n 0 ≤ 1/4)
    (rate : W.r n 0 ≤ exp (-m)^n) : u ≤ exp (-m)^n := by
  have e := all_boxes W n hn v hv
  rw [trace] at e
  exact (purity r0 rc hu hz h1 h2 e).trans rate

theorem spectral_gap {x u m : ℝ} {n : ℕ} (hn : 2 ≤ n) (hx : 0 ≤ x)
    (term : x^n ≤ u) (trace : u ≤ exp (-m)^n) : x ≤ exp (-m) :=
  (pow_le_pow_iff_left₀ hx (exp_pos _).le (by omega : n ≠ 0)).mp (term.trans trace)

theorem energy {l L m : ℝ} (hp : 0 < l) (hP : 0 < L)
    (contraction : l/L ≤ exp (-m)) : m ≤ log (L/l) := by
  have h := log_le_log (div_pos hp hP) contraction
  rw [log_exp, log_div hp.ne' hP.ne'] at h
  rw [log_div hP.ne' hp.ne']
  linarith

theorem chord {x a b f g F G s d : ℝ} (ha : a ≤ x) (hb : x ≤ b)
    (upper : f ≤ F + s*(x-a)) (lower : G + d*(x-a) ≤ g) :
    f - g ≤ F - G + max 0 (s-d)*(b-a) := by
  nlinarith [mul_le_mul_of_nonneg_right (le_max_right 0 (s-d)) (sub_nonneg.mpr ha),
    mul_le_mul_of_nonneg_left hb (le_max_left 0 (s-d))]

theorem log_derivative {c f : ℝ} (hc : 0 < c) : (f/3)/c = f/(3*c) := by
  field_simp

theorem tail_amgm {a b k : ℝ} (hk : 0 ≤ k) :
    2*k*a*b ≤ k*a^2+k*b^2 := by nlinarith [mul_nonneg hk (sq_nonneg (a-b))]

end YM
