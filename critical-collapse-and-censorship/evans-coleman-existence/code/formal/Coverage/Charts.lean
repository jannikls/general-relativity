module
public import Contours.Outer
public import Coverage.Ordinary

/-! Local transfer interpolation for arbitrary dyadic enlargement.
Here f takes the scaled frequency as its argument. Both sample radii
and coefficient errors have to be charged on top of aliasing. -/
@[expose] public section
namespace Coverage

open ModeBounds Contours Metric

structure Chart where
  k : ℕ
  p : ℕ
  b : ℕ

def Chart.valid (m bits : ℕ) (g : Chart) : Bool :=
  decide (0 < g.k ∧ g.k ≤ m ∧ 0 < g.p ∧ g.b + 2 + bits ≤ g.p * g.k)

structure LocalBound (f : ℂ → ℂ) (g : Chart) : Prop where
  analytic : DifferentiableOn ℂ f (closedBall 0 (2^g.p))
  bound : ∀ s ∈ sphere (0:ℂ) (2^g.p), ‖f s‖ ≤ (2:ℝ)^g.b

variable {g : Chart} {f : ℂ → ℂ} {m bits : ℕ}

theorem LocalBound.coeff (h : LocalBound f g) (n : ℕ) :
    ‖coefficient f n‖ ≤ (2:ℝ)^g.b * (1/2^g.p)^n := by
  have hc := Complex.norm_iteratedDeriv_le_of_forall_mem_sphere_norm_le n
    (by positivity) (h.analytic.diffContOnCl_ball Set.Subset.rfl) h.bound
  have hp : (0:ℝ) < n.factorial := by exact_mod_cast n.factorial_pos
  rw [coefficient,norm_div,Complex.norm_natCast,div_le_iff₀ hp]
  apply hc.trans_eq
  rw [div_pow,one_pow]
  ring

theorem LocalBound.expansion (h : LocalBound f g) (hp : 0 < g.p)
    {z : ℂ} (hz : ‖z‖ ≤ 1) :
    HasSum (fun n ↦ coefficient f n * z^n) (f z) := by
  have h' : z ∈ ball (0:ℂ) (2^g.p) := by
    rw [mem_ball,dist_zero_right]
    exact hz.trans_lt (one_lt_pow₀ (by norm_num) hp.ne')
  have he := Complex.hasSum_taylorSeries_on_ball
    (h.analytic.diffContOnCl_ball Set.Subset.rfl).differentiableOn h'
  convert he with n
  · simp only [coefficient,sub_zero,smul_eq_mul]
    ring

theorem dyadic_alias (h : g.valid m bits = true) :
    2*(2:ℝ)^g.b*(1/2^g.p)^g.k/(1-1/2^g.p) ≤ 1/2^bits := by
  obtain ⟨_,_,hp,hk⟩ := of_decide_eq_true h
  have hr : 1/2 ≤ 1-1/(2:ℝ)^g.p := by
    have hu : (2:ℝ) ≤ 2^g.p := by
      simpa using pow_le_pow_right₀ (show (1:ℝ) ≤ 2 by norm_num) hp
    linarith [one_div_le_one_div_of_le (by norm_num) hu]
  apply (div_le_div_of_nonneg_left (by positivity) (by norm_num) hr).trans
  rw [div_pow,one_pow,← pow_mul]
  have hle := pow_le_pow_right₀ (show (1:ℝ) ≤ 2 by norm_num) hk
  rw [pow_add,pow_add] at hle
  field_simp
  nlinarith only [hle]

theorem local_interpolation (h : LocalBound f g) (ok : g.valid m bits = true)
    {ω z : ℂ} (hω : IsPrimitiveRoot ω g.k) (hz : ‖z‖ ≤ 1) (w d : ℕ → ℂ) :
    ‖f z - synth g.k d z‖ ≤ 1/2^bits +
      (∑ i ∈ Finset.range g.k, ‖f (ω^i) - w i‖) +
      (∑ j ∈ Finset.range g.k, ‖fourier ω g.k w j - d j‖) := by
  obtain ⟨hk,_,hp,_⟩ := of_decide_eq_true ok
  have hr : 1/(2:ℝ)^g.p < 1 := by
    rw [div_lt_iff₀ (by positivity),one_mul]
    exact one_lt_pow₀ (by norm_num) hp.ne'
  have hv : ∀ i < g.k, HasSum (fun j ↦ coefficient f j * (ω^i)^j) (f (ω^i)) :=
    fun i _ ↦ h.expansion hp (by rw [norm_pow,hω.norm'_eq_one hk.ne',one_pow])
  apply (interpolation_error hk hω _ _ w d hv hz (h.expansion hp hz)
    (by positivity) hr h.coeff).trans
  exact add_le_add_left (add_le_add_left (dyadic_alias ok) _) _

end Coverage
