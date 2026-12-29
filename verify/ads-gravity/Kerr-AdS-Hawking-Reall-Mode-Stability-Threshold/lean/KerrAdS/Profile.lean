module
public import KerrAdS.Endpoints
public import Mathlib.Analysis.Complex.RealDeriv
public import Mathlib.Analysis.Calculus.Deriv.Slope
public import Mathlib.Tactic.LinearCombination

/-! Regularized plus coefficient, its actual horizon jets and the physical wave. -/
@[expose] public section
noncomputable section
namespace KerrAdS
open Set Filter Topology

def Tx (R t x : ℝ) : ℂ := ↑(R*t*(x^2-1) : ℝ)*Complex.I
def Tx' (R t x : ℝ) : ℂ := ↑(2*R*t*x)*Complex.I

theorem deriv_Tx (R t x : ℝ) : HasDerivAt (Tx R t) (Tx' R t x) x := by
  unfold Tx Tx'
  convert ((((hasDerivAt_id' x).pow 2).sub_const 1).const_mul
    (R*t)).ofReal_comp.mul_const Complex.I using 1
  simp only [Nat.cast_ofNat,Nat.reduceSub,pow_one]
  push_cast
  ring

theorem deriv_Tx' (R t x : ℝ) :
    HasDerivAt (Tx' R t) (↑(2*R*t)*Complex.I) x := by
  unfold Tx'
  simpa only [mul_one] using
    (((hasDerivAt_id' x).const_mul (2*R*t)).ofReal_comp.mul_const Complex.I)

theorem horizon_F (a q : ℝ) : F a q 1 = 0 := by unfold F; ring

/-- Smooth inputs. The phase factor E is exp Φ. Only its logarithmic
derivative on the open interval and its nonvanishing are used. -/
structure Profile where
  f : ℝ → ℂ
  d : ℝ → ℂ
  dd : ℝ → ℂ
  E : ℝ → ℂ

namespace Profile
variable {a q R t L x : ℝ} {w : Profile}

def residual (a q R t L : ℝ) (w : Profile) (x : ℝ) : ℂ :=
  ↑(F a q x)*w.dd x - (2*Tx R t x + ↑(F' a q x))*w.d x +
    (3*Tx' R t x + ↑(F'' a q x)/2 - ↑L)*w.f x

structure Ingoing (a q R t L : ℝ) (w : Profile) : Prop where
  first : ∀ x ∈ Icc (0:ℝ) 1, HasDerivAt w.f (w.d x) x
  second : ∀ x ∈ Icc (0:ℝ) 1, HasDerivAt w.d (w.dd x) x
  third : ∃ v, HasDerivAt w.dd v 1
  unit : ∀ x ∈ Icc (0:ℝ) 1, w.E x ≠ 0
  regular : ContinuousOn w.E (Icc 0 1)
  phase : ∀ x ∈ Ioo (0:ℝ) 1,
    HasDerivAt w.E (w.E x * Tx R t x / ↑(F a q x)) x
  equation : ∀ x ∈ Ioo (0:ℝ) 1, residual a q R t L w x = 0

/-- A left-hand interval suffices to determine both endpoint jets. -/
theorem jets_at_one {g : ℝ → ℂ} {d : ℂ}
    (h : HasDerivAt g d 1) (hz : ∀ x ∈ Ioo (0:ℝ) 1, g x = 0) :
    g 1 = 0 ∧ d = 0 := by
  have he : ∀ᶠ x in 𝓝[<] (1:ℝ), g x = 0 :=
    (eventually_mem_set.mpr (Ioo_mem_nhdsLT zero_lt_one)).mono hz
  have h₀ : g 1 = 0 := tendsto_nhds_unique
    (h.continuousAt.tendsto.mono_left nhdsWithin_le_nhds)
    (tendsto_const_nhds.congr' (he.mono fun _ hx => hx.symm))
  refine ⟨h₀,tendsto_nhds_unique (h.tendsto_slope.mono_left (nhdsLT_le_nhdsNE 1))
    (tendsto_const_nhds.congr' ?_)⟩
  filter_upwards [he] with x hx
  simp [slope_def_module,hx,h₀]

theorem horizon_rows (hw : Ingoing a q R t L w) :
    ↑(F' a q 1)*w.d 1 = A₀ a q R t L*w.f 1 ∧
    A₁ a q R t L*w.d 1+A₂ a q R t*w.f 1 = 0 := by
  obtain ⟨u,hu⟩ := hw.third
  have hx : (1:ℝ) ∈ Icc 0 1 := ⟨zero_le_one,le_rfl⟩
  have h := ((((deriv_F a q 1).ofReal_comp.mul hu).sub
    ((((deriv_Tx R t 1).const_mul 2).add (deriv_F' a q 1).ofReal_comp).mul
      (hw.second 1 hx))).add
    (((((deriv_Tx' R t 1).const_mul 3).add
      ((deriv_F'' a q 1).ofReal_comp.div_const 2)).sub_const ↑L).mul
      (hw.first 1 hx)))
  obtain ⟨h₀,h₁⟩ := jets_at_one (g := residual a q R t L w) h hw.equation
  unfold residual at h₀
  simp only [Pi.add_apply, Tx,Tx',horizon_F,
    Complex.ofReal_zero] at h₀ h₁
  unfold A₀ A₁ A₂
  push_cast at h₀ h₁ ⊢
  constructor
  · linear_combination -h₀
  · linear_combination h₁

/-- These totalized quotients assign zero at x = 1. Continuity of the
value and weighted derivative will be proved only after ruling out the pole. -/
def val (a q : ℝ) (w : Profile) (x : ℝ) : ℂ := w.f x / ↑(F a q x) / w.E x

def flux (a q R t : ℝ) (w : Profile) (x : ℝ) : ℂ :=
  w.d x / w.E x - (↑(F' a q x) + Tx R t x) * val a q w x

def slopeP (a q R t : ℝ) (w : Profile) (x : ℝ) : ℂ :=
  flux a q R t w x / ↑(F a q x)

def wave (a q R t : ℝ) (w : Profile) : Wave :=
  ⟨fun x => (val a q w x).re, fun x => (val a q w x).im,
    fun x => (slopeP a q R t w x).re, fun x => (slopeP a q R t w x).im⟩

theorem remove_zero {f g : ℝ → ℂ} {u : ℂ} (h : HasDerivAt f 0 1)
    (k : HasDerivAt g u 1) (hu : u ≠ 0) (hf : f 1 = 0) (hg : g 1 = 0) :
    ContinuousAt (fun x => f x / g x) 1 := by
  have ht := h.tendsto_slope.div k.tendsto_slope hu
  rw [zero_div] at ht
  have hp : Tendsto (fun x => f x / g x) (𝓝[≠] (1:ℝ)) (𝓝 (0:ℂ)) := by
    refine ht.congr' ?_
    filter_upwards [self_mem_nhdsWithin] with x hx
    have hn : (↑(x-1) : ℂ) ≠ 0 := Complex.ofReal_ne_zero.mpr (sub_ne_zero.mpr hx)
    simp only [Pi.div_apply,slope_def_module,hf,hg,sub_zero,Complex.real_smul,
      Complex.ofReal_inv]
    exact mul_div_mul_left _ _ (inv_ne_zero hn)
  have hc := continuousAt_update_same.mpr hp
  have he : Function.update (fun x => f x / g x) 1 0 = (fun x => f x / g x) := by
    funext x
    by_cases h₁ : x = 1
    · simp [h₁,hf]
    · simp [h₁]
  rwa [he] at hc

theorem continuity (hr : HR a q) (hw : Ingoing a q R t L w)
    (h₀ : w.f 1 = 0) (h₁ : w.d 1 = 0) :
    ContinuousOn (val a q w) (Icc 0 1) ∧ ContinuousOn (flux a q R t w) (Icc 0 1) := by
  have hc : ContinuousOn (fun x => w.f x / ↑(F a q x)) (Icc (0:ℝ) 1) := by
    intro x hx
    apply ContinuousAt.continuousWithinAt
    rcases hx.2.eq_or_lt with he|hl
    · subst x
      exact remove_zero (by rw [← h₁]; exact hw.first 1 hx)
        (deriv_F a q 1).ofReal_comp (Complex.ofReal_ne_zero.mpr (horizon_slope hr).ne)
        h₀ (by simp [horizon_F])
    · exact (hw.first x hx).continuousAt.div (deriv_F a q x).ofReal_comp.continuousAt
        (Complex.ofReal_ne_zero.mpr (F_pos hr hx.1 hl).ne')
  have hv : ContinuousOn (val a q w) (Icc 0 1) := hc.div hw.regular hw.unit
  have hd : ContinuousOn w.d (Icc 0 1) :=
    fun x hx => (hw.second x hx).continuousAt.continuousWithinAt
  have ht : ContinuousOn (fun x => ↑(F' a q x) + Tx R t x) (Icc 0 1) :=
    fun x _ => ((deriv_F' a q x).ofReal_comp.add (deriv_Tx R t x)).continuousAt.continuousWithinAt
  exact ⟨hv,(hd.div hw.regular hw.unit).sub (ht.mul hv)⟩

theorem weighted (hr : HR a q) (R t : ℝ)
    (h₁ : w.d 1 = 0) (hx : x ∈ Icc (0:ℝ) 1) :
    ↑(F a q x)*slopeP a q R t w x = flux a q R t w x := by
  rcases hx.2.eq_or_lt with he|hl
  · subst x
    simp [slopeP,flux,val,horizon_F,h₁]
  · exact mul_div_cancel₀ _ (Complex.ofReal_ne_zero.mpr (F_pos hr hx.1 hl).ne')

theorem traces (hr : HR a q) (hw : Ingoing a q R t L w)
    (h₀ : w.f 1 = 0) (h₁ : w.d 1 = 0) :
    Regular (wave a q R t w) (F a q) 0 1 := by
  obtain ⟨hv,hf⟩ := continuity hr hw h₀ h₁
  refine ⟨Complex.continuous_re.comp_continuousOn hv,Complex.continuous_im.comp_continuousOn hv,
    (Complex.continuous_re.comp_continuousOn hf).congr ?_,
    (Complex.continuous_im.comp_continuousOn hf).congr ?_⟩
  · intro x hx
    simpa [wave] using congrArg Complex.re (weighted hr R t h₁ hx)
  · intro x hx
    simpa [wave] using congrArg Complex.im (weighted hr R t h₁ hx)

theorem deriv_val (hr : HR a q) (hw : Ingoing a q R t L w) (hx : x ∈ Ioo (0:ℝ) 1) :
    HasDerivAt (val a q w) (slopeP a q R t w x) x := by
  have hf := Complex.ofReal_ne_zero.mpr (F_pos hr hx.1.le hx.2).ne'
  have hu := hw.unit x (Ioo_subset_Icc_self hx)
  convert (((hw.first x (Ioo_subset_Icc_self hx)).div
    (deriv_F a q x).ofReal_comp hf).div (hw.phase x hx) hu) using 1
  · rfl
  simp only [Pi.div_apply,slopeP,flux,val]
  field_simp
  ring

def potential (a q R t L x : ℝ) : ℂ :=
  (↑(F' a q x)+Tx R t x)^2/↑(F a q x) - 3/2*↑(F'' a q x) + ↑L - 4*Tx' R t x

theorem deriv_flux (hr : HR a q) (hw : Ingoing a q R t L w) (hx : x ∈ Ioo (0:ℝ) 1) :
    HasDerivAt (flux a q R t w) (potential a q R t L x * val a q w x) x := by
  have hf := Complex.ofReal_ne_zero.mpr (F_pos hr hx.1.le hx.2).ne'
  have hu := hw.unit x (Ioo_subset_Icc_self hx)
  have he := hw.equation x hx
  unfold residual at he
  convert (((hw.second x (Ioo_subset_Icc_self hx)).div (hw.phase x hx) hu).sub
    (((deriv_F' a q x).ofReal_comp.add (deriv_Tx R t x)).mul (deriv_val hr hw hx))) using 1
  · rfl
  simp only [Pi.add_apply,slopeP,flux,val,potential]
  linear_combination (norm := (field_simp; ring)) -1 / (↑(F a q x)*w.E x) * he

theorem pot_real (hq : R^2 = q) (a t L x : ℝ) :
    (potential a q R t L x).re = Vrad a q t L x := by
  subst q
  unfold potential Vrad Tx Tx'
  simp only [div_eq_mul_inv,← Complex.ofReal_inv,Complex.mul_re,Complex.mul_im,
    Complex.add_re,Complex.add_im,Complex.ofReal_re,Complex.ofReal_im,Complex.sub_re,
    Complex.I_re,Complex.I_im,pow_two,Complex.re_ofNat,Complex.im_ofNat]
  norm_num
  ring

theorem ode (hr : HR a q) (hq : R^2 = q) (hw : Ingoing a q R t L w) :
    RadialODE a q t L (wave a q R t w) := by
  intro x hx
  have hp := deriv_val hr hw hx
  have hf := deriv_flux hr hw hx
  have hflux : HasDerivAt (fun z => ↑(F a q z) * slopeP a q R t w z)
      (potential a q R t L x * val a q w x) x := by
    refine hf.congr_of_eventuallyEq ?_
    filter_upwards [Ioo_mem_nhds hx.1 hx.2] with z hz
    exact mul_div_cancel₀ _ (Complex.ofReal_ne_zero.mpr (F_pos hr hz.1.le hz.2).ne')
  refine ⟨(potential a q R t L x).im,
    Complex.reCLM.hasFDerivAt.comp_hasDerivAt x hp,
    Complex.imCLM.hasFDerivAt.comp_hasDerivAt x hp,?_,?_⟩
  · simpa [wave,Function.comp_def,pot_real hq] using
      Complex.reCLM.hasFDerivAt.comp_hasDerivAt x hflux
  · simpa [wave,Function.comp_def,pot_real hq] using
      Complex.imCLM.hasFDerivAt.comp_hasDerivAt x hflux

end Profile
end KerrAdS
