import Joint.Angular
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Analysis.Real.Pi.Bounds
noncomputable section
namespace QG.Grid
open MeasureTheory Set Real
set_option linter.concreteInstances false
set_option maxHeartbeats 1000000

def D (B : Bool) (L : ℝ) : ℝ := if B then (L-20)*(L-28) else L^2
def angular (a : Atom) := D a.B (cas a.J)
def F (a : Atom) := angular a - 1296 * row (diff 0 2) a - 200 * row (diff 0 10) a

def part (B : Bool) (j : ℕ) := {w : Atom | w.B = B ∧ w.J = j}

variable [MeasurableSpace Atom] {μ : Measure Atom} {W : ℝ}

def slice (μ : Measure Atom) (W : ℝ) (B : Bool) (j : ℕ) :=
  W * ∫ a, (part B j).indicator F a ∂μ

omit [MeasurableSpace Atom] in
theorem monomial (i : ℕ) (u : ℝ) (h : 0 ≤ u) :
    (∫ x in Ioc (0:ℝ) u, x^i) = u^(i+1)/(i+1) := by
  rw [← intervalIntegral.integral_of_le h, integral_pow]
  simp

theorem clip (hc : CapData μ W) (hs : ∀ᵐ a ∂μ, Admiss a) (hi : Integrable F μ)
    (B : Bool) (j k : ℕ) (d b t : ℝ) (ht : 0 ≤ t) (hu : t ≤ 1)
    (pos : ∀ x : ℝ, 0 < x → x ≤ t → 0 ≤ d-b*x^k)
    (neg : ∀ x : ℝ, t < x → x ≤ 1 → d-b*x^k ≤ 0)
    (bound : ∀ a ∈ part B j, Admiss a → F a ≤ d-b*a.x^k) :
    slice μ W B j ≤ weight B j * (d*t^4/4 - b*t^(3+k+1)/(↑(3+k:ℕ)+1)) := by
  let Z := Ioc (0:ℝ) t
  let f := Z.indicator fun x => d-b*x^k
  let g := fun x : ℝ => d*x^3 - b*x^(3+k)
  have he : (fun x => x^3 * f x) = Z.indicator g := by
    funext x
    by_cases h : x ∈ Z
    · simp [f,g,h,pow_add]; ring
    · simp [f,h]
  have hg : IntegrableOn g (Ioc 0 1) :=
    ((show Continuous g by unfold g; fun_prop).continuousOn.integrableOn_Icc).mono_set Ioc_subset_Icc_self
  have hm : Measurable f := (by fun_prop : Measurable (fun x : ℝ => d-b*x^k)).indicator measurableSet_Ioc
  have hp : ∀ x ∈ Ioc (0:ℝ) 1, 0 ≤ f x := by
    intro x h
    by_cases hz : x ∈ Z
    · simpa [f,hz] using pos x h.1 hz.2
    · simp [f,hz]
  obtain ⟨int,h⟩ := hc.dominated B j f hm hp (by rw [he]; exact hg.indicator measurableSet_Ioc)
  have lim : (part B j).indicator F ≤ᵐ[μ] band B j f := by
    filter_upwards [hs] with a ha
    by_cases hz : a ∈ part B j
    · rw [indicator_of_mem hz,band,ite_eq_left (show a.B = B ∧ a.J = j from hz)]
      apply (bound a hz ha).trans
      by_cases hy : a.x ≤ t
      · simp [f, show a.x ∈ Z from ⟨ha.2.1,hy⟩]
      · rw [show f a.x = 0 by simp [f, show a.x ∉ Z from fun hh => hy hh.2]]
        exact neg _ (lt_of_not_ge hy) ha.2.2
    · rw [indicator_of_notMem hz,band,ite_eq_right (show ¬(a.B = B ∧ a.J = j) from hz)]
  apply (mul_le_mul_of_nonneg_left (integral_mono_ae (hi.indicator (hc.see B j)) int lim)
    hc.positive.le).trans
  rw [he, integral_indicator measurableSet_Ioc, Measure.restrict_restrict measurableSet_Ioc,
    show Z ∩ Ioc 0 1 = Z from inter_eq_left.mpr (Ioc_subset_Ioc_right hu)] at h
  have iz (c : ℝ) (n : ℕ) : IntegrableOn (fun x => c*x^n) Z :=
    ((show Continuous (fun x : ℝ => c*x^n) by fun_prop).continuousOn.integrableOn_Icc).mono_set Ioc_subset_Icc_self
  unfold g Z at h
  rw [integral_sub (iz _ _) (iz _ _),integral_const_mul, integral_const_mul,
      monomial _ _ ht,monomial _ _ ht] at h
  convert h using 1
  push_cast
  ring

def dn (B : Bool) (j : ℕ) : ℤ :=
  let L : ℤ := j * ((j:ℤ)+1)
  if B then (L-20)*(L-28) else L^2
def bn (B : Bool) (j : ℕ) : ℤ := 1296*nInt B j 0 2 + 200*min 0 (nInt B j 0 10)
def rn (B : Bool) (j : ℕ) : ℤ := (2*j+1) * (if B then 1 else 2)

def low (B : Bool) (j : ℕ) : ℤ :=
  let d := dn B j
  let b := bn B j
  let r := rn B j
  if b ≤ d then (10000*r*(3*d-2*b)+11)/12
  else (10000*r*d^3+12*b^2-1)/(12*b^2)

def check (B : Bool) (j : ℕ) : Bool :=
  let d := dn B j
  let b := bn B j
  let r := rn B j
  let z := low B j
  decide (0 ≤ d ∧ (if b ≤ d then 10000*r*(3*d-2*b) ≤ 12*z
    else 10000*r*d^3 ≤ 12*b^2*z))

theorem small (hc : CapData μ W) (hs : ∀ᵐ a ∂μ, Admiss a) (hi : Integrable F μ)
    (B : Bool) (j : ℕ) (ht : check B j = true) :
    slice μ W B j ≤ (low B j : ℝ)/10000 := by
  let d : ℝ := dn B j
  let b : ℝ := bn B j
  let z : ℝ := low B j
  have hw : weight B j = (rn B j : ℝ) := by unfold weight rn; split <;> push_cast <;> ring
  have bound : ∀ a ∈ part B j, Admiss a → F a ≤ d-b*a.x^2 := by
    rintro ⟨c,i,x⟩ ⟨rfl,rfl⟩ ha
    have hj : c = true → 4 ≤ i := fun h => by simpa [h] using ha.1
    change D c (cas i) - 1296 * diff 0 2 c (cas i) x - 200 * diff 0 10 c (cas i) x ≤
      (dn c i : ℝ) - (bn c i : ℝ)*x^2
    rw [diff_eq hj,diff_eq hj]
    have eq : D c (cas i) = (dn c i : ℝ) := by unfold D dn cas; split <;> push_cast <;> ring
    rw [eq,bn]
    push_cast
    have hx : 0 < x := ha.2.1
    have hy : x ≤ 1 := ha.2.2
    have hk : x^10 ≤ x^2 := pow_le_pow_of_le_one hx.le hy (by decide)
    rcases le_total (0:ℝ) (nInt c i 0 10 : ℝ) with h|h
    · rw [min_eq_left h]
      linarith [mul_nonneg (pow_nonneg hx.le 10) h]
    · rw [min_eq_right h]
      linarith [mul_le_mul_of_nonpos_right hk h]
  simp only [check,decide_eq_true_eq] at ht
  have hd : 0 ≤ d := by unfold d; exact_mod_cast ht.1
  by_cases hh : bn B j ≤ dn B j
  · have hb : b ≤ d := by unfold b d; exact_mod_cast hh
    have hz : 10000*weight B j*(3*d-2*b) ≤ 12*z := by
      rw [hw]
      unfold d b z
      have hh2 := ht.2
      rw [ite_eq_left hh] at hh2
      exact_mod_cast hh2
    have hh := clip hc hs hi B j 2 d b 1 zero_le_one le_rfl (by
      intro x hx hu
      exact sub_nonneg.mpr ((mul_le_mul_of_nonneg_right hb (sq_nonneg _)).trans
        (mul_le_of_le_one_right hd (pow_le_one₀ hx.le hu)))) (by intros; linarith) bound
    change _ ≤ z/10000
    push_cast at hh
    linarith only [hh,hz]
  · have hb : d < b := by unfold b d; exact_mod_cast lt_of_not_ge hh
    have bp := hd.trans_lt hb
    have hz : 10000*weight B j*d^3 ≤ 12*b^2*z := by
      rw [hw]
      unfold d b z
      have hh2 := ht.2
      rw [ite_eq_right hh] at hh2
      exact_mod_cast hh2
    let t := Real.sqrt (d/b)
    have ht0 : 0 ≤ t := Real.sqrt_nonneg _
    have ht2 : t^2 = d/b := Real.sq_sqrt (by positivity)
    have ht1 : t ≤ 1 := (sq_le_sq₀ ht0 zero_le_one).mp (by rw [ht2,one_pow]; exact (div_le_one bp).mpr hb.le)
    have eq : b*t^2 = d := by rw [ht2,mul_div_cancel₀ _ bp.ne']
    have hh := clip hc hs hi B j 2 d b t ht0 ht1 (by
      intro x hx hu
      rw [← eq]; exact sub_nonneg.mpr (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hx.le hu _) bp.le))
      (by intro x hx _; rw [← eq]; exact sub_nonpos.mpr (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ ht0 hx.le _) bp.le)) bound
    apply hh.trans
    change weight B j * (d*t^4/4 - b*t^6/((↑(5:ℕ):ℝ)+1)) ≤ z/10000
    rw [show t^4=(d/b)^2 by rw [← ht2]; ring,show t^6=(d/b)^3 by rw [← ht2]; ring]
    push_cast
    field_simp
    linarith only [hz]
end QG.Grid
