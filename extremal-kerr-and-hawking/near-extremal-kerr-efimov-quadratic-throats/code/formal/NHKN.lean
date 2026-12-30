import Mathlib
open Set Filter Topology
namespace NHKN
noncomputable section

def kernel (s x : ℝ) := 2 / (1 + (s*x)^2)^3
def I (s : ℝ) := ∫ x in (0:ℝ)..1, kernel s x
def weight (s : ℝ) := (1+s^2)*(1-s^2)^2
def rotating (s : ℝ) := 199/90 - 137/60 * (weight s * I s) - 2
def singlet := (199:ℝ)/90 - 137/60 * (weight 0 * I 0) - 3

theorem kernel_cont (s : ℝ) : Continuous (kernel s) := by
  unfold kernel
  fun_prop (disch := intro x; positivity)

theorem integral_cont : Continuous I := by
  apply intervalIntegral.continuous_parametric_intervalIntegral_of_continuous' (f := kernel)
  unfold Function.uncurry kernel
  fun_prop (disch := intro x; positivity)

theorem integral_pos (s : ℝ) : 0 < I s := by
  apply intervalIntegral.integral_pos zero_lt_one (kernel_cont s).continuousOn
  · intro x _
    unfold kernel
    positivity
  · exact ⟨0, by simp, by norm_num [kernel]⟩

theorem integral_anti {s t : ℝ} (hs : 0 ≤ s) (h : s ≤ t) : I t ≤ I s := by
  apply intervalIntegral.integral_mono_on zero_le_one
    ((kernel_cont t).intervalIntegrable _ _) ((kernel_cont s).intervalIntegrable _ _)
  intro x hx
  have hx0 := hx.1
  unfold kernel
  apply div_le_div_of_nonneg_left (by norm_num) (by positivity)
  have ht := hs.trans h
  gcongr

def primitive (s x : ℝ) :=
  x*(5+3*(s*x)^2)/(4*(1+(s*x)^2)^2) + 3/(4*s)*Real.arctan (s*x)

set_option maxHeartbeats 800000 in
theorem integral_formula {s : ℝ} (hs : 0 < s) :
    I s = (5+3*s^2)/(4*(1+s^2)^2)+3/(4*s)*Real.arctan s := by
  have h (x : ℝ) : HasDerivAt (primitive s) (kernel s x) x := by
    have d := (hasDerivAt_id' x).const_mul s
    have dx := d.pow 2
    have den : (4:ℝ)*(1+(s*x)^2)^2 ≠ 0 := by positivity
    have dn := (hasDerivAt_id' x).mul ((dx.const_mul 3).const_add 5)
    have dd := ((dx.const_add 1).pow 2).const_mul 4
    have da := ((Real.hasDerivAt_arctan (s*x)).comp x d).const_mul (3/(4*s))
    convert (dn.div dd den).add da using 1
    · rfl
    simp only [kernel, Pi.pow_apply, Pi.mul_apply]
    field_simp
    ring
  unfold I
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt (f := primitive s)
      (fun x _ => h x) ((kernel_cont s).intervalIntegrable _ _)]
  simp [primitive]

theorem rotating_cont : Continuous rotating := by
  have h := integral_cont
  unfold rotating weight
  fun_prop

theorem weight_drop {x y : ℝ} (hx : 0 ≤ x) (h : x < y) (hy : y ≤ 1) :
    (1+y)*(1-y)^2 < (1+x)*(1-x)^2 := by
  have k' : 0 < (1-y)*(1+y+x) + x*(1-x) + (y-x) := by
    have : 0 < y := by linarith
    have : 0 < y-x := by linarith
    have : 0 ≤ 1-x := by linarith
    have : 0 ≤ 1-y := by linarith
    positivity
  nlinarith [mul_pos (sub_pos.mpr h) k']

theorem strict_area : StrictMonoOn rotating (Icc 0 1) := by
  intro s hs t ht h
  have hs0 := hs.1
  have ht0 := ht.1
  have hsq : s^2 < t^2 := by nlinarith
  have ht1 : t^2 ≤ 1 := by nlinarith [ht.2]
  have hw : weight t < weight s := weight_drop (sq_nonneg _) hsq ht1
  have hw0 : 0 ≤ weight t := by unfold weight; positivity
  have hp := lt_of_le_of_lt (mul_le_mul_of_nonneg_left (integral_anti hs0 h.le) hw0)
    (mul_lt_mul_of_pos_right hw (integral_pos s))
  unfold rotating
  linarith

theorem integral_zero : I 0 = 2 := by norm_num [I, kernel, intervalIntegral.integral_const]

theorem kerr_area : rotating 1 = 19/90 := by norm_num [rotating, weight]

theorem rn_area : singlet = -241/45 := by norm_num [singlet, weight, integral_zero]

theorem rn_right : rotating 0 = -196/45 := by norm_num [rotating, weight, integral_zero]

theorem jump : Tendsto rotating (𝓝[>] 0) (𝓝 (singlet+1)) := by
  have e : singlet+1 = rotating 0 := by rw [rn_right, rn_area]; norm_num
  rw [e]
  exact rotating_cont.continuousWithinAt

theorem unique_zero : ∃! s : ℝ, s ∈ Ioo (0:ℝ) 1 ∧ rotating s = 0 := by
  obtain ⟨s,hs,he⟩ := intermediate_value_Icc zero_le_one rotating_cont.continuousOn
    (show (0:ℝ) ∈ Icc (rotating 0) (rotating 1) by rw [rn_right,kerr_area]; constructor <;> norm_num)
  refine ⟨s, ⟨⟨hs.1.lt_of_ne ?_,hs.2.lt_of_ne ?_⟩,he⟩, ?_⟩
  · rintro rfl
    norm_num [rn_right] at he
  · rintro rfl
    norm_num [kerr_area] at he
  · rintro x ⟨hx,ex⟩
    exact strict_area.injOn (Ioo_subset_Icc_self hx) hs (ex.trans he.symm)

-- With x=1/r+ at Q=1, 4πT=x−x³ and F₁/β=x−x³+2x⁵/5.

theorem rn_free (x : ℝ) :
    x-x^3+2*x^5/5-2/5 = (x-1)^2*(2*x^3+4*x^2+x-2)/5 := by ring

def shift (β x : ℝ) := -8*β*(2*x^3+4*x^2+x-2)/(5*x^2*(x+1)^2)

theorem rn_shift_id (β x : ℝ) (hx : 0 < x) :
    -(shift β x)*(x-x^3)^2/8 = β*(x-x^3+2*x^5/5-2/5) := by
  unfold shift
  field_simp
  ring

theorem rn_shift (β : ℝ) : Tendsto (shift β) (𝓝 1) (𝓝 (-2*β)) := by
  have h : ContinuousAt (shift β) 1 := by
    unfold shift
    fun_prop (disch := norm_num)
  have v : shift β 1 = -2*β := by unfold shift; ring
  rw [← v]
  exact h

theorem kerr_shift (β t : ℝ) : (4*Real.pi*β*(2*t) - 2*(4*Real.pi*β*t)) = 0 := by ring

theorem scalar_drop (α r : ℝ) (h : r = 0) : α*r^2 = 0 := by rw [h]; ring

theorem rn_poly (l c : ℝ) :
    c^2-2*c*(l*(l+1))-2*c+(l*(l+1))^2-2*l*(l+1) =
    (c-l*(l-1))*(c-(l+1)*(l+2)) := by ring

theorem rn_positive (l : ℕ) (p c : ℝ) (h : c = (l:ℝ)*(l+1)+p^2) :
    0 < c+1/4 := by rw [h]; positivity

theorem rn_exclude (l : ℕ) (p c : ℝ) (hc : c ≤ -1/4) :
    0 < (l:ℝ)*(l+1)+p^2-c := by
  have h : 0 ≤ (l:ℝ)*(l+1)+p^2 := by positivity
  linarith

-- Nonvanishing of the normalized rank witnesses from the connection variation.
-- p is the mass times the throat radius. This also covers the limiting p = 0.
theorem rn_minors (c p v : ℝ) (hc : c ≤ -1/4) (hv : 6 ≤ v) :
    0 < p^2-c ∧ 0 < (c-6)^2*(p^2+2-c)^3/2 ∧
    -(p^2+v-c)^5*(c^2-2*c*v-2*c+v^2-2*v)^2/8 < 0 := by
  have h₀ : 0 < p^2-c := by nlinarith
  have h₁ : 0 < p^2+2-c := by linarith
  have h₂ : 0 < p^2+v-c := by linarith
  have h₃ : 0 < (c-6)^2 := sq_pos_of_ne_zero (by linarith)
  have he : 0 < c^2-2*c*v-2*c+v^2-2*v := by
    nlinarith [sq_nonneg (c-v), mul_nonpos_of_nonpos_of_nonneg
      (show c ≤ 0 by linarith) (show 0 ≤ v by linarith)]
  refine ⟨h₀, by positivity, ?_⟩
  have hh : 0 < (p^2+v-c)^5*(c^2-2*c*v-2*c+v^2-2*v)^2 := by positivity
  linarith

open Matrix in
theorem cancellation {g p : Type*} [Fintype g] [DecidableEq g] [Fintype p] [DecidableEq p]
    (G : Matrix g g ℂ) (P : Matrix p p ℂ)
    (X : Matrix g (p ⊕ g) ℂ) (Y : Matrix p g ℂ) :
    (fromBlocks G X 0 (fromBlocks P Y 0 G)).det = P.det*G.det^2 := by
  rw [det_fromBlocks_zero₂₁, det_fromBlocks_zero₂₁]
  ring

theorem charge_gap (t : ℝ) (ht : t ≤ 1/2) :
    (1:ℝ)/4 ≤ 4*t*(1-t)+(1-t)*(1-5*t) := by nlinarith [sq_nonneg (t-1/2)]

theorem efimov (ν c : ℝ) (n : ℕ) :
    Real.exp (c-n*Real.pi/ν) / Real.exp (c-((n:ℝ)+1)*Real.pi/ν) =
      Real.exp (Real.pi/ν) := by
  rw [← Real.exp_sub]
  congr 1
  ring

theorem temp_ratio (ε η : ℝ) (h : 0 < ε) (k : 0 < η) :
    (ε/(4*Real.pi*(1+ε))) / (η/(4*Real.pi*(1+η))) =
      ε/η * ((1+η)/(1+ε)) := by
  field_simp

theorem ratio_limit (L : ℕ → ℝ) (ν : ℝ)
    (h : Tendsto (fun n => L (n+1)-L n) atTop (𝓝 (Real.pi/ν)))
    (hL : Tendsto L atTop atTop) :
    Tendsto (fun n => (Real.exp (-L n)/(4*Real.pi*(1+Real.exp (-L n)))) /
      (Real.exp (-L (n+1))/(4*Real.pi*(1+Real.exp (-L (n+1)))))) atTop
      (𝓝 (Real.exp (Real.pi/ν))) := by
  have he : Tendsto (fun n => Real.exp (-L n)) atTop (𝓝 0) :=
    Real.tendsto_exp_atBot.comp (tendsto_neg_atTop_atBot.comp hL)
  have he' : Tendsto (fun n => Real.exp (-L (n+1))) atTop (𝓝 0) :=
    he.comp (tendsto_add_atTop_nat 1)
  have hc : Tendsto (fun _ : ℕ => (1:ℝ)) atTop (𝓝 1) := tendsto_const_nhds
  have hh := ((Real.continuous_exp.tendsto _).comp h).mul (((hc.add he').div (hc.add he)) (by norm_num))
  simp only [add_zero, div_one, mul_one] at hh
  refine hh.congr' (Eventually.of_forall fun n => ?_)
  simp only [Function.comp_apply, Pi.div_apply]
  rw [temp_ratio _ _ (Real.exp_pos _) (Real.exp_pos _), ← Real.exp_sub]
  ring_nf

end
end NHKN
#print axioms NHKN.kernel_cont
#print axioms NHKN.integral_cont
#print axioms NHKN.integral_pos
#print axioms NHKN.integral_anti
#print axioms NHKN.integral_formula
#print axioms NHKN.rotating_cont
#print axioms NHKN.weight_drop
#print axioms NHKN.strict_area
#print axioms NHKN.integral_zero
#print axioms NHKN.kerr_area
#print axioms NHKN.rn_area
#print axioms NHKN.rn_right
#print axioms NHKN.jump
#print axioms NHKN.unique_zero
#print axioms NHKN.rn_free
#print axioms NHKN.rn_shift_id
#print axioms NHKN.rn_shift
#print axioms NHKN.kerr_shift
#print axioms NHKN.scalar_drop
#print axioms NHKN.rn_poly
#print axioms NHKN.rn_positive
#print axioms NHKN.rn_exclude
#print axioms NHKN.charge_gap
#print axioms NHKN.efimov
#print axioms NHKN.temp_ratio
#print axioms NHKN.ratio_limit
#print axioms NHKN.rn_minors
#print axioms NHKN.cancellation
