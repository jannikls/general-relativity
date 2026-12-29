import Joint.Discrete
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
noncomputable section
namespace QG.Wit
open MeasureTheory Set
set_option linter.concreteInstances false
set_option maxHeartbeats 1500000

abbrev waves : MeasurableSpace Atom :=
  ⨅ b, ⨅ j, MeasurableSpace.map (Atom.mk b j) (inferInstance : MeasurableSpace ℝ)
attribute [local instance] waves

theorem inc (b j) : Measurable (Atom.mk b j) :=
  measurable_iff_le_map.mpr (iInf_le_of_le b (iInf_le _ j))

theorem seen (P : Atom → Prop) (h : ∀ b j, MeasurableSet {x | P ⟨b,j,x⟩}) :
    MeasurableSet {a | P a} :=
  MeasurableSpace.measurableSet_iInf.mpr fun b =>
    MeasurableSpace.measurableSet_iInf.mpr fun j => h b j

theorem meas (f : Atom → ℝ) (h : ∀ b j, Measurable fun x => f ⟨b,j,x⟩) :
    Measurable f := fun _ ht => seen _ fun b j => h b j ht

def ν := volume.restrict (Ioc (1/2:ℝ) 1)

def raw : List Site → Measure Atom
  | [] => 0
  | s::l => (s.p : ENNReal) • ν.map (Atom.mk s.B s.J) + raw l

def μ (l : List Site) := ENNReal.ofReal (2/(evalI l ones : ℝ)) • raw l

theorem supported {l : List Site} (h : ∀ s ∈ l, good s) :
    ∀ᵐ a ∂μ l, Admiss a := by
  apply Measure.ae_smul_measure
  induction l with
  | nil => simp [raw]
  | cons s l ih =>
    rw [raw, ae_add_measure_iff]
    refine ⟨Measure.ae_smul_measure ?_ _, ih (fun t ht => h t (List.mem_cons_of_mem _ ht))⟩
    have hm : MeasurableSet {a | Admiss a} := by
      apply seen
      intro b j
      by_cases hg : if b = true then 4 ≤ j else j % 2 = 0
      · simp only [Admiss,hg,true_and]
        exact measurableSet_Ioc
      · simp [Admiss,hg]
    rw [ae_map_iff (inc s.B s.J).aemeasurable hm]
    filter_upwards [ae_restrict_mem (μ := volume) measurableSet_Ioc] with x hx
    refine ⟨h s (by simp), ?_, hx.2⟩
    linarith [hx.1]

def prod (F : Bool → ℕ → ℤ) (g : ℝ → ℝ) (a : Atom) := (F a.B a.J : ℝ) * g a.x

theorem rawMean (l : List Site) (F : Bool → ℕ → ℤ) {g : ℝ → ℝ}
    (hm : Measurable g) (hi : Integrable g ν) :
    Mean (raw l) (prod F g) ((evalI l F : ℝ) * ∫ x, g x ∂ν) := by
  induction l with
  | nil => exact ⟨integrable_zero_measure,by simp [raw,evalI]⟩
  | cons s l ih =>
    let f := Atom.mk s.B s.J
    have hf := (inc s.B s.J).aemeasurable (μ := ν)
    have me := (meas (prod F g) fun b j => hm.const_mul (F b j : ℝ)).aestronglyMeasurable (μ := ν.map f)
    have hi' : Integrable (prod F g) (ν.map f) :=
      (integrable_map_measure me hf).mpr (hi.const_mul (F s.B s.J : ℝ))
    have hi'' := hi'.smul_measure (c := (s.p : ENNReal)) (by simp)
    rw [raw]
    refine ⟨hi''.add_measure ih.integrable,?_⟩
    rw [integral_add_measure hi'' ih.integrable, ih.value, integral_smul_measure,
        integral_map hf me]
    change (s.p : ENNReal).toReal • (∫ x, (F s.B s.J : ℝ) * g x ∂ν) + _ = _
    rw [integral_const_mul, smul_eq_mul]
    simp only [evalI,List.map_cons,List.sum_cons,ENNReal.toReal_natCast]
    push_cast
    ring

variable {l : List Site} {N : ℕ}

theorem realization (H : Fits l N) (F : Bool → ℕ → ℤ) {g : ℝ → ℝ}
    (hm : Measurable g) (hi : Integrable g ν) :
    Mean (μ l) (prod F g) (2/(evalI l ones : ℝ) * ((evalI l F : ℝ) * ∫ x, g x ∂ν)) := by
  have hd : 0 < (evalI l ones : ℝ) := by exact_mod_cast H.mass
  have h := rawMean l F hm hi
  refine ⟨h.integrable.smul_measure ENNReal.ofReal_ne_top, ?_⟩
  rw [μ, integral_smul_measure, ENNReal.toReal_ofReal (by positivity), smul_eq_mul, h.value]

theorem powInt (k : ℕ) : Integrable (fun x => x^k) ν :=
  ((continuous_id.pow k).continuousOn.integrableOn_Icc).mono_set Ioc_subset_Icc_self

theorem invInt (k : ℕ) : Integrable (fun x => (x⁻¹)^k) ν := by
  have h : ContinuousOn (fun x : ℝ => (x⁻¹)^k) (Icc (1/2) 1) :=
    (continuousOn_id.inv₀ (fun x hx => by change x ≠ 0; linarith [hx.1])).pow k
  exact h.integrableOn_Icc.mono_set Ioc_subset_Icc_self

theorem fitted (H : Fits l N) {i j : ℕ} (a : i < j) (b : 2 ≤ i+j) (d : i+j ≤ N) :
    Mean (μ l) (row (diff i j)) 0 := by
  have m := realization H (line i j) (by fun_prop) (powInt (i+j))
  rw [H.rows _ _ a b d] at m
  simp only [Int.cast_zero, zero_mul,mul_zero] at m
  have e : row (diff i j) =ᵐ[μ l] prod (line i j) (fun x => x^(i+j)) := by
    filter_upwards [supported H.ok] with w hw
    have h : w.B = true → 4 ≤ w.J := fun hb => by simpa [hb] using hw.1
    unfold row prod line
    rw [diff_eq h, mul_comm]
  exact ⟨m.integrable.congr e.symm,(integral_congr_ae e).trans m.value⟩

end QG.Wit
