import Mathlib

/- Algebraic certificates for the packet and forward moment problems.
   The dispersion identities and the analytic kernel estimates are separate inputs. -/
namespace Grav
open Finset
noncomputable section

def ell (j : ℕ) : ℝ := (j : ℝ) * (j + 1)
def spin (opp : Bool) (j : ℕ) : ℝ := if opp then 21 - ell j else -ell j
def N (opp : Bool) (j : ℕ) : ℝ := if opp then ell j - 20 else ell j

theorem ell_mono {i j : ℕ} (h : i ≤ j) : ell i ≤ ell j := by
  unfold ell
  have v : (i : ℝ) ≤ j := by exact_mod_cast h
  exact mul_le_mul v (by linarith) (by positivity) (by positivity)

theorem spin4_weight : spin true 4 = 1 := by norm_num [spin, ell]
theorem spin5_weight : spin true 5 = -9 := by norm_num [spin, ell]
theorem spin2_weight : spin false 2 = -6 := by norm_num [spin, ell]
theorem equal_sign (j : ℕ) : spin false j ≤ 0 := by
  simp [spin,ell]; positivity

theorem high_sign {j : ℕ} (hj : 5 ≤ j) : spin true j ≤ -9 := by
  have h := ell_mono hj
  norm_num [ell,spin] at *
  linarith

theorem only_four {j : ℕ} {o : Bool} (had : o = true → 4 ≤ j)
    (hp : 0 < spin o j) : o = true ∧ j = 4 := by
  cases o with
  | false => exact False.elim ((not_lt.mpr (equal_sign j)) hp)
  | true =>
    have h := had rfl
    by_cases h4 : j = 4
    · exact ⟨rfl,h4⟩
    · have h5 := high_sign (j := j) (by omega)
      linarith

theorem derivative_equal (l : ℝ) : ((1 - 2*l) - 1)/2 = -l := by ring
theorem derivative_opp (l : ℝ) : ((41 - 2*l) + 1)/2 = 21-l := by ring

theorem cost_split (o : Bool) (j : ℕ) :
    N o j + spin o j = if o then 1 else 0 := by
  cases o <;> simp [spin,N]; ring

theorem N_pos {j : ℕ} {o : Bool} (had : o = true → 4 ≤ j) : 0 ≤ N o j := by
  cases o with
  | false => simp [N,ell]; positivity
  | true =>
    have h := ell_mono (had rfl)
    norm_num [N,ell] at *
    linarith

theorem atom_gap {j : ℕ} {o : Bool} {r q : ℝ}
    (had : o = true → 4 ≤ j) (hr : 0 ≤ r)
    (hgap : o = true → j = 4 → r ≤ q) :
    spin o j * r ≤ if o = true ∧ j = 4 then q else 0 := by
  split
  · rename_i h
    obtain ⟨rfl,rfl⟩ := h
    simpa [spin4_weight] using hgap rfl rfl
  · rename_i h
    exact mul_nonpos_of_nonpos_of_nonneg (le_of_not_gt (fun hp => h (only_four had hp))) hr

theorem spectral_gap {ι : Type} (s : Finset ι) (o : ι → Bool) (j : ι → ℕ)
    (w r : ι → ℝ) (q : ℝ) (had : ∀ i ∈ s, o i = true → 4 ≤ j i)
    (hw : ∀ i ∈ s, 0 ≤ w i) (hr : ∀ i ∈ s, 0 ≤ r i)
    (hg : ∀ i ∈ s, o i = true → j i = 4 → r i ≤ q) :
    ∑ i ∈ s, spin (o i) (j i) * r i * w i ≤
      q * ∑ i ∈ s, (if o i = true ∧ j i = 4 then w i else 0) := by
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i hi
  have h := mul_le_mul_of_nonneg_right (atom_gap (had i hi) (hr i hi) (hg i hi)) (hw i hi)
  split_ifs at * <;> simpa using h

theorem no_four {x w q : ℝ} (hx : 0 ≤ x) (h : x ≤ q*w) (hz : w = 0) : x = 0 := by
  subst w
  linarith

theorem pol_cone {b d w x : ℝ} (hd : d ≤ b-w) (hx : x ≤ w) :
    d+x ≤ b := by linarith

theorem strict_support {x b q : ℝ} (hx : 0 < x) (hb : 0 ≤ b) (h : x ≤ q*b) :
    0 < q := by
  by_contra! hq
  linarith [mul_nonpos_of_nonpos_of_nonneg hq hb]

theorem mass_ceiling {x b d y : ℝ} (hx : 0 < x) (hy : 0 < y)
    (h : x ≤ (b-d)/y) : y ≤ (b-d)/x := by
  rw [le_div_iff₀ hx, mul_comm]
  exact (le_div_iff₀ hy).mp h

theorem cap_ceiling {x g y : ℝ} (hx : 0 < x) (hg : 0 < g)
    (h : 5*g*x*y^5 ≤ 144) : y^5 ≤ 144/(5*g*x) := by
  rw [le_div_iff₀ (by positivity), mul_comm]
  exact h

theorem log_ratio {h e : ℝ} (hh : 0 < h) (he : 0 < e) :
    Real.log h - Real.log (e*h) = -Real.log e := by
  rw [Real.log_mul he.ne' hh.ne']
  ring

theorem pole_power (h e : ℝ) : h^8 - (e*h)^8 = h^8*(1-e^8) := by ring

def a : ℝ := 1/120
def b : ℝ := 1/4480
def c : ℝ := b/18
def A : ℝ := a - b/2
def C : ℝ := b - c/2
def loss : ℝ := a/32

theorem slope_pos : 0 < C := by norm_num [C,b,c]
theorem intercept_pos : 0 < A-C-loss := by norm_num [A,C,loss,a,b,c]
theorem tail_switch : A < 38*C := by norm_num [A,C,a,b,c]
theorem kernel_low {n r : ℝ} (hn : n ≤ 18) (hr : r ≤ 1) :
    A-C*n ≤ a-b*n-(b-c*n)*r/2 := by
  unfold A C
  have h : 0 ≤ b - c*n := by norm_num [b,c]; linarith
  nlinarith [mul_nonneg h (sub_nonneg.mpr hr)]

theorem kernel_high {n r : ℝ} (hn : 18 ≤ n) (_hr : 0 ≤ r) (hu : r ≤ 1) :
    A-C*n ≤ a-b*n-(b-c*n)*r/2 + 7*c*n*(n-10*r)/64 := by
  have h : 0 ≤ (n-18)*n := mul_nonneg (by linarith) (by linarith)
  have k : 0 ≤ n*(1-r) := mul_nonneg (by linarith) (by linarith)
  norm_num [A,C,a,b,c]
  nlinarith

theorem kernel_scale {n r k : ℝ} (hr : r ≥ 1) (hk : k ≥ 0)
    (hl : A-C*n ≤ k) : A-C*n ≤ r^2*k := by
  exact hl.trans (le_mul_of_one_le_left hk (by nlinarith))

theorem alternating_pair {u v : ℝ} (h : 2*v ≤ u) : u/2 ≤ u-v := by linarith
theorem narrow_low {u e : ℝ} (h : u*e ≤ 1/8) (hp : 0 ≤ u*e) :
    2*a*(u*e)^2 ≤ loss := by
  norm_num [loss,a]
  nlinarith [mul_nonneg (show 0 ≤ 1/8-u*e by linarith) (show 0 ≤ 1/8+u*e by linarith)]

theorem narrow_high {e g : ℝ} (he : 0 < e) (hg : 0 < g) :
    16 / (g*(1/(8*e))) = 128*e/g := by field_simp; norm_num

theorem cap_trace (y : ℝ) : 2*(y/4) + y/2 = y := by ring

theorem packet_dual {B D X Ntot T : ℝ}
    (hn : Ntot + X ≤ B-D) (ht : A*B-C*Ntot ≤ T) :
    (A-C)*B+C*(D+X) ≤ T := by
  nlinarith [mul_le_mul_of_nonneg_left hn slope_pos.le]

theorem packet_budget {B D X T E L f R : ℝ}
    (hw : (A-C)*B+C*(D+X) ≤ T) (hcut : T-E ≤ L+f*X)
    (he : E ≤ loss*B+R) :
    (A-C-loss)*B+C*D+(C-f)*X ≤ L+R := by linarith

theorem quartic_upper {B D X L f R : ℝ}
    (h : (A-C-loss)*B+C*D+(C-f)*X ≤ L+R) :
    B ≤ (L+R-C*D-(C-f)*X)/(A-C-loss) := by
  rw [le_div_iff₀ intercept_pos]
  linarith

theorem cubic_upper {B D X L f R : ℝ} (hd : 0 ≤ D) (hx : D+X ≤ B)
    (h : (A-C-loss)*B+C*D+(C-f)*X ≤ L+R) :
    (A-loss-f)*X ≤ L+R := by
  nlinarith [mul_le_mul_of_nonneg_left (show X ≤ B by linarith) intercept_pos.le,
    mul_nonneg slope_pos.le hd]

theorem critical {x u z : ℝ} (h : x ≤ u) (hz : z^2/4 = x) : z^2 ≤ 4*u := by
  linarith

theorem mix_nonneg {B D X : ℝ} (hx : 0 ≤ X) (h : D+X ≤ B) :
    0 ≤ (B-D-X)/10 ∧ 0 ≤ (9*(B-D)+X)/10 := by constructor <;> linarith

theorem mix_total (B D X : ℝ) : D + (B-D-X)/10 + (9*(B-D)+X)/10 = B := by ring
theorem mix_moment (B D X : ℝ) : (9*(B-D)+X)/10 - 9*((B-D-X)/10) = X := by ring
theorem mix_action (B D X : ℝ) :
    A*D + A*((9*(B-D)+X)/10) + (A-10*C)*((B-D-X)/10) =
    (A-C)*B+C*(D+X) := by ring

theorem cap_atom {w z : ℝ} (hw : 0 ≤ w) (hu : w ≤ 1) :
    z*w ≤ max z 0 := by
  rcases le_total z 0 with h|h
  · exact (mul_nonpos_of_nonpos_of_nonneg h hw).trans (le_max_right _ _)
  · exact (mul_le_of_le_one_right h hu).trans (le_max_left _ _)

theorem filled_atom {z : ℝ} : z*(if 0 ≤ z then (1:ℝ) else 0) = max z 0 := by
  split <;> simp [max_def] <;> intro <;> linarith

theorem cap_tail (t d : ℝ) (h : 0 < t*d) :
    1/(4*(t*d)^4) - (t*d)/(5*(t*d)^5) = 1/(20*(t*d)^4) := by
  generalize t*d = v at *
  field_simp
  ring

theorem dual_at_optimizer {S t x : ℝ} (_ht : 0 < t) (h : S = (9-5*x)*t^5) :
    11/4 + 9*t/5 + S/(20*t^4) - t*x = 11/4 + S/(4*t^4) := by
  rw [h]
  field_simp
  ring

theorem cap_saturator {S t x : ℝ} (ht : 0 < t) (h : S = (9-5*x)*t^5) :
    9/5 - S/(5*t^5) = x := by rw [h]; field_simp; ring

theorem cap_lower_fill (r : ℝ) : 1-5*(9*(1-r^5)/5)/9 = r^5 := by ring
theorem cap_upper_axis {x : ℝ} (h : x ≤ 9/5) : 0 ≤ 9-5*x := by linarith

theorem cap_finite_spin {x z : ℝ} (h : x = -6*z) (hp : 0 ≤ x) (hz : 0 ≤ z) :
    x = 0 ∧ z = 0 := by constructor <;> linarith

open MeasureTheory

theorem continuum_gap {Ω : Type} [MeasurableSpace Ω] (μ : Measure Ω)
    (o : Ω → Bool) (j : Ω → ℕ) (r : Ω → ℝ) (q : ℝ)
    (had : ∀ i, o i = true → 4 ≤ j i) (hr : ∀ i, 0 ≤ r i)
    (hg : ∀ i, o i = true → j i = 4 → r i ≤ q)
    (hi : Integrable (fun i => spin (o i) (j i) * r i) μ)
    (hm : Integrable (fun i => if o i = true ∧ j i = 4 then (1:ℝ) else 0) μ) :
    (∫ i, spin (o i) (j i) * r i ∂μ) ≤
    q * (∫ i, if o i = true ∧ j i = 4 then (1:ℝ) else 0 ∂μ) := by
  rw [← integral_const_mul]
  apply integral_mono hi (hm.const_mul q)
  intro i
  change spin (o i) (j i) * r i ≤ q * (if o i = true ∧ j i = 4 then (1:ℝ) else 0)
  have h := atom_gap (had i) (hr i) (hg i)
  split_ifs at * <;> simpa using h

theorem continuum_packet {Ω : Type} [MeasurableSpace Ω] (μ : Measure Ω) [IsFiniteMeasure μ]
    (k n : Ω → ℝ) (hk : Integrable k μ) (hn : Integrable n μ)
    (hb : ∀ i, A-C*n i ≤ k i) :
    A * μ.real Set.univ - C * (∫ i, n i ∂μ) ≤ ∫ i, k i ∂μ := by
  have h := integral_mono ((integrable_const A).sub (hn.const_mul C)) hk hb
  change (∫ i, A - C*n i ∂μ) ≤ _ at h
  rw [integral_sub (integrable_const A) (hn.const_mul C), integral_const,
    integral_const_mul, smul_eq_mul, mul_comm _ A] at h
  exact h

theorem integrated_cap {Ω : Type} [MeasurableSpace Ω] (μ : Measure Ω)
    (z w : Ω → ℝ) (hw : ∀ i, 0 ≤ w i) (hu : ∀ i, w i ≤ 1)
    (hi : Integrable (fun i => z i*w i) μ) (hp : Integrable (fun i => max (z i) 0) μ) :
    (∫ i, z i * w i ∂μ) ≤ ∫ i, max (z i) 0 ∂μ :=
  integral_mono hi hp (fun i => cap_atom (hw i) (hu i))

theorem tower_divergence (logStep : ℝ) (h : 0 < logStep) (bound : ℝ)
    (hs : ∀ n : ℕ, (n:ℝ)*logStep ≤ bound) : False := by
  obtain ⟨n, hn⟩ := exists_nat_gt (bound/logStep)
  exact (not_lt.mpr (hs n)) ((div_lt_iff₀ h).mp hn)

theorem tower_contradiction {L T R : ℝ} (hl : T+R < L) (ht : L ≤ T+R) :
    False := (not_lt.mpr ht) hl

end
end Grav
