import ReturnPath

noncomputable section
namespace Junction
set_option autoImplicit false
set_option maxHeartbeats 420000
open Set MeasureTheory
open scoped ContDiff

abbrev Base := ℝ × ℝ
def segment (x : Base) (t : ℝ) : Base := (t*x.1,x.2)
def slope (f : Base → ℝ) (x : Base) (t : ℝ) :=
  fderiv ℝ f (segment x t) ((1,0) : Base)
def quotient (f : Base → ℝ) (x : Base) := ∫ t in (0:ℝ)..1, slope f x t

theorem slopes_smooth (U : Set Base) (hu : IsOpen U)
    (star : ∀ x ∈ U, ∀ t ∈ Icc (0:ℝ) 1, segment x t ∈ U)
    (f : Base → ℝ) (sf : ContDiffOn ℝ ∞ f U) :
    ContDiffOn ℝ ∞ (Function.uncurry (slope f)) (U ×ˢ Icc (0:ℝ) 1) := by
  have D : ContDiffOn ℝ ∞ (fderiv ℝ f) U := sf.fderiv_of_isOpen hu (by simp)
  have S : ContDiffOn ℝ ∞ (Function.uncurry (slope f)) (U ×ˢ Icc (0:ℝ) 1) := by
    have H : ContDiffOn ℝ ∞ (Function.uncurry segment) (U ×ˢ Icc (0:ℝ) 1) := by
      unfold Function.uncurry segment
      fun_prop
    exact (D.comp H (fun x hx => star _ hx.1 _ hx.2)).clm_apply contDiffOn_const
  exact S

theorem along_line (U : Set Base) (hu : IsOpen U)
    (star : ∀ x ∈ U, ∀ t ∈ Icc (0:ℝ) 1, segment x t ∈ U)
    (f : Base → ℝ) (sf : ContDiffOn ℝ ∞ f U)
    (x : Base) (hx : x ∈ U) (t : ℝ) (ht : t ∈ uIcc (0:ℝ) 1) :
    HasDerivAt (fun v => f (segment x v)) (slope f x t*x.1) t := by
    rw [uIcc_of_le zero_le_one] at ht
    have H := (sf.contDiffAt (hu.mem_nhds (star x hx t ht))).differentiableAt
      (by simp : (∞ : ℕ∞ω) ≠ 0)
    have L : HasDerivAt (segment x) ((x.1,0) : Base) t := by
      have Z := (((hasDerivAt_id' t).mul_const x.1).prodMk (hasDerivAt_const t x.2))
      rw [one_mul] at Z
      exact Z
    have Z := H.hasFDerivAt.comp_hasDerivAt t L
    rw [show ((x.1,0) : Base) = x.1 • ((1,0) : Base) by ext <;> simp,
      map_smul,smul_eq_mul,mul_comm] at Z
    exact Z

theorem smooth_removal (U : Set Base) (hu : IsOpen U)
    (star : ∀ x ∈ U, ∀ t ∈ Icc (0:ℝ) 1, segment x t ∈ U)
    (f : Base → ℝ) (sf : ContDiffOn ℝ ∞ f U)
    (zero : ∀ x ∈ U, x.1 = 0 → f x = 0) :
    ContDiffOn ℝ ∞ (quotient f) U ∧ ∀ x ∈ U, quotient f x*x.1 = f x := by
  have S := slopes_smooth U hu star f sf
  constructor
  · have K := ContDiffOn.parametric_integral (f := slope f) hu isCompact_Icc
      Ioc_subset_Icc_self S (by simp : volume (Ioc (0:ℝ) 1) ≠ ⊤)
    exact K.congr (fun _ _ => intervalIntegral.integral_of_le zero_le_one)
  intro x hx
  have G := along_line U hu star f sf x hx
  have T : ContinuousOn (slope f x) (Icc (0:ℝ) 1) :=
    S.continuousOn.comp (f := fun t : ℝ => (x,t)) (continuous_const.prodMk continuous_id).continuousOn
      (fun _ ht => ⟨hx,ht⟩)
  have i : IntervalIntegrable (fun t => slope f x t*x.1) volume 0 1 := by
    apply ContinuousOn.intervalIntegrable
    rw [uIcc_of_le zero_le_one]
    exact T.mul continuousOn_const
  have R := intervalIntegral.integral_eq_sub_of_hasDerivAt (f := fun u => f (segment x u)) (f' := fun t => slope f x t*x.1) G i
  rw [intervalIntegral.integral_mul_const,zero _ (star x hx 0 ⟨le_rfl,zero_le_one⟩)
    (by simp [segment]),sub_zero,show segment x 1 = x by simp [segment]] at R
  exact R

def numerator (c f C Fr Fp : Base → ℝ) (x : Base) :=
  c x*Fp x-f x*C x*Fr x

theorem through_turn (U : Set Base) (hu : IsOpen U)
    (star : ∀ x ∈ U, ∀ t ∈ Icc (0:ℝ) 1, segment x t ∈ U)
    (c f C Fr Fp : Base → ℝ)
    (sc : ContDiffOn ℝ ∞ c U) (sf : ContDiffOn ℝ ∞ f U)
    (sC : ContDiffOn ℝ ∞ C U) (sr : ContDiffOn ℝ ∞ Fr U) (sp : ContDiffOn ℝ ∞ Fp U)
    (radius : ∀ x ∈ U, 0 < x.2) (neg : ∀ x ∈ U, Fp x < 0)
    (sgn : ∀ x ∈ U, C x < 0) (form : ∀ x ∈ U, f x = 1+c x/x.2)
    (cancel : ∀ x ∈ U, x.1 = 0 → f x*C x*Fr x = c x*Fp x) :
    ∃ A : Base → ℝ, ContDiffOn ℝ ∞ A U ∧ ∀ x ∈ U,
      (x.1 ≠ 0 → A x = numerator c f C Fr Fp x/(x.1*Fp x)) ∧
      (2*f x*C x/Fp x)*(1-C x*Fr x/(x.2*Fp x)) - A x*(2*x.1*C x/(x.2*Fp x))
        = 2*C x/Fp x ∧ 0 < 2*C x/Fp x := by
  let N := numerator c f C Fr Fp
  have S : ContDiffOn ℝ ∞ N U := (sc.mul sp).sub ((sf.mul sC).mul sr)
  obtain ⟨reg,eq⟩ := smooth_removal U hu star N S
    (fun x hx j => sub_eq_zero.mpr (cancel x hx j).symm)
  refine ⟨quotient N / Fp, reg.div sp (fun x hx => (neg x hx).ne), ?_⟩
  intro x hx
  have W := eq x hx
  have P := neg x hx
  have B := sgn x hx
  have nz := P.ne
  simp only [Pi.div_apply]
  refine ⟨?_,?_,div_pos_of_neg_of_neg (by linarith) P⟩
  · intro j
    change quotient N x / Fp x = N x / (x.1 * Fp x)
    rw [← W]
    field_simp
  · apply Turn.regular_frame _ _ _ (c x) _ _ _ _ (radius x hx) P (form x hx)
    rw [div_mul_eq_mul_div,div_mul_cancel₀ _ nz]
    exact W

theorem causal_barrier (r s t u ε C : ℝ) (width : 0 < ε) (speed : ε*C < 1)
    (time : u < t) (inside : t < ε*(r-2)) (causal : r-s ≤ C*(t-u)) :
    u < ε*(s-2) := by
  nlinarith [mul_lt_mul_of_pos_right speed (sub_pos.mpr time),
    mul_le_mul_of_nonneg_left causal width.le]

end Junction
