import Mathlib.Algebra.DualNumber
import Mathlib.Basic.Complex.Basic
import Mathlib.LinearAlgebra.Matrix.Rank
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
The domain for the first part is M > 0, h = Λ / 3 ≥ 0 and a ≠ 0.
The chosen roots are +a and -a, in that order. All changes of the
regular Kerr parameters have already been absorbed into the reference
circle. U and V are the two remaining changes in its coefficients.
-/

noncomputable section

namespace KdsKernelSeal
open Matrix
set_option maxHeartbeats 1500000

def X (a h : ℝ) : ℝ := 1 + h*a^2

theorem X_pos (a : ℝ) {h : ℝ} (hh : 0 ≤ h) : 0 < X a h := by
  unfold X
  positivity

def jet (x dx : ℝ) : DualNumber ℝ := (x, dx)

@[simp] theorem jet_fst (x dx : ℝ) : (jet x dx).fst = x := rfl
@[simp] theorem jet_snd (x dx : ℝ) : (jet x dx).snd = dx := rfl

def angular (M a h n b : ℝ) (p : DualNumber ℝ) : DualNumber ℝ :=
  (jet (a^2) 0 - p^2) * (1 + jet h 0 * p^2) +
    jet 0 (2*n) * p + jet 0 (2*b*M) * p^3

/-- Formal p derivative, in the unshifted angular coordinate. -/
def slope (M a h n b : ℝ) (p : DualNumber ℝ) : DualNumber ℝ :=
  jet (2*h*a^2 - 2) 0 * p - jet (4*h) 0 * p^3 + jet 0 (2*n) + jet 0 (6*b*M) * p^2

/-- The coefficient called slope is indeed the linear Taylor coefficient.
This identity has no division and works at a varying dual root. -/
theorem slope_remainder (M a h n b : ℝ) (p x : DualNumber ℝ) :
    angular M a h n b (p+x) = angular M a h n b p + x * slope M a h n b p +
      x^2 * (jet (a^2) 0 * jet h 0 - 1 - jet h 0 * (6*p^2 + 4*p*x + x^2)
        + jet 0 (2*b*M) * (3*p+x)) := by
  have hc : jet (2*h*a^2 - 2) 0 = 2 * jet h 0 * jet (a^2) 0 - 2 := by
    rw [show (2 : DualNumber ℝ) = jet 2 0 from rfl]
    apply TrivSqZeroExt.ext <;> simp [DualNumber.snd_mul, -TrivSqZeroExt.snd_mul]

  have hq : jet (4*h) 0 = 4 * jet h 0 := by
    rw [show (4 : DualNumber ℝ) = jet 4 0 from rfl]
    apply TrivSqZeroExt.ext <;> simp [DualNumber.snd_mul, -TrivSqZeroExt.snd_mul]

  have hb : jet 0 (6*b*M) = 3 * jet 0 (2*b*M) := by
    rw [show (3 : DualNumber ℝ) = jet 3 0 from rfl]
    apply TrivSqZeroExt.ext <;> simp [DualNumber.snd_mul, -TrivSqZeroExt.snd_mul]
    ring

  unfold angular slope
  rw [hc, hq, hb]
  ring

/-- (A+B p²)/B₀, with B/B₀ = 1+εV, (A+a²B)/B₀ = εU. -/
def axis (a U V : ℝ) (p : DualNumber ℝ) : DualNumber ℝ :=
  jet (-(a^2)) (U-a^2*V) + jet 1 V * p^2

def C (M a h n b d : ℝ) : ℝ := 2*n + 6*b*M*a^2 + (-2-10*h*a^2)*d

variable (M a h n b d U V : ℝ)

theorem north_jets :
    angular M a h n b (jet a d) = jet 0 (2*a*(n+b*M*a^2-X a h*d)) ∧
    slope M a h n b (jet a d) = jet (-2*a*X a h) (C M a h n b d) ∧
    axis a U V (jet a d) = jet 0 (U+2*a*d) := by
  refine ⟨?_, ?_, ?_⟩ <;> apply TrivSqZeroExt.ext <;>
    simp [angular, slope, axis, C, X, pow_succ, DualNumber.snd_mul, -TrivSqZeroExt.snd_mul] <;> ring

theorem south_jets :
    angular M a h n b (jet (-a) d) = jet 0 (-2*a*(n+b*M*a^2-X a h*d)) ∧
    slope M a h n b (jet (-a) d) = jet (2*a*X a h) (C M a h n b d) ∧
    axis a U V (jet (-a) d) = jet 0 (U-2*a*d) := by
  refine ⟨?_, ?_, ?_⟩ <;> apply TrivSqZeroExt.ext <;>
    simp [angular, slope, axis, C, X, pow_succ, DualNumber.snd_mul, -TrivSqZeroExt.snd_mul] <;> ring

theorem jet_zero (u : ℝ) : jet 0 u = 0 ↔ u = 0 := by
  constructor
  · intro hu
    exact congrArg TrivSqZeroExt.snd hu
  · rintro rfl
    rfl

/-- Squared elementary flatness eliminates the absolute value.
The normalization by B₀² changes the target 4 to (2aX)². -/
theorem flat_iff {s : ℝ} (hs : s ≠ 0) (ds t : ℝ) :
    (jet 1 t * jet s ds)^2 = jet (s^2) 0 ↔ ds+s*t = 0 := by
  have he : (jet 1 t * jet s ds)^2 = jet (s^2) (2*s*(ds+s*t)) := by
    apply TrivSqZeroExt.ext <;> simp [pow_two, DualNumber.snd_mul, -TrivSqZeroExt.snd_mul]
    ring
  rw [he]
  constructor
  · intro hn
    have hz : 2*s*(ds+s*t) = 0 := congrArg TrivSqZeroExt.snd hn
    exact (mul_eq_zero.mp hz).resolve_left (mul_ne_zero (by norm_num) hs)
  · intro hn
    rw [hn, mul_zero]

/-- The four linearized root and conicity conditions give this matrix
after multiplying each row by X. Columns are n, b, U, V, in that order. -/
def poleMatrix (M a h : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  !![2*a, 2*M*a^3, X a h, 0;
     -2*a, -2*M*a^3, X a h, 0;
     -8*h*a^2, 4*M*a^2*X a h-8*h*M*a^4, 0, -2*a*(X a h)^2;
     -8*h*a^2, 4*M*a^2*X a h-8*h*M*a^4, 0, 2*a*(X a h)^2]

theorem determinant :
    (poleMatrix M a h).det = -64*M*a^4*(X a h)^4 := by
  rw [Matrix.det_succ_row_zero (n := 3)]
  simp [Fin.sum_univ_succ, Matrix.det_fin_three, Matrix.submatrix_apply,
    poleMatrix, Fin.succAbove]
  ring

variable {M a h n b d U V : ℝ}

theorem nonsingular (hM : 0 < M) (ha : a ≠ 0) (hh : 0 ≤ h) :
    (poleMatrix M a h).det ≠ 0 := by
  rw [determinant]
  have hx := X_pos a hh
  positivity

theorem rank_four (hM : 0 < M) (ha : a ≠ 0) (hh : 0 ≤ h) :
    (poleMatrix M a h).rank = 4 := by
  simpa using Matrix.rank_of_det_ne_zero (nonsingular hM ha hh)

theorem matrix_rows (hd : X a h * d = n + b*M*a^2) (U V : ℝ) :
    (poleMatrix M a h).mulVec ![n,b,U,V] =
      ![X a h * (U+2*a*d), X a h * (U-2*a*d),
        X a h * (C M a h n b d + (-2*a*X a h)*V),
        X a h * (C M a h n b d + (2*a*X a h)*V)] := by
  unfold X at hd
  funext i
  fin_cases i <;>
    simp [poleMatrix, Matrix.mulVec, dotProduct, Fin.sum_univ_succ, C, X]
  · linear_combination -2*a*hd
  · linear_combination 2*a*hd
  · linear_combination (2+10*h*a^2)*hd
  · linear_combination (2+10*h*a^2)*hd

/-- The two root displacements may initially differ. -/
theorem root_displacements (ha : a ≠ 0) (hh : 0 ≤ h) {dN dS : ℝ}
    (hp : angular M a h n b (jet a dN) = 0)
    (hm : angular M a h n b (jet (-a) dS) = 0) :
    X a h * dN = n + b*M*a^2 ∧ dS = dN ∧ dN = (n+b*M*a^2) / X a h := by
  rw [(north_jets M a h n b dN 0 0).1, jet_zero] at hp
  rw [(south_jets M a h n b dS 0 0).1, jet_zero] at hm
  have ep := (sub_eq_zero.mp
    ((mul_eq_zero.mp hp).resolve_left (mul_ne_zero (by norm_num) ha))).symm
  have em := (sub_eq_zero.mp
    ((mul_eq_zero.mp hm).resolve_left (mul_ne_zero (by norm_num) ha))).symm
  have hx := (X_pos a hh).ne'
  exact ⟨ep, mul_left_cancel₀ hx (em.trans ep.symm),
    (eq_div_iff hx).mpr ((mul_comm _ _).trans ep)⟩

/-- After imposing the two common-axis equations the residual signed
slopes have exactly the same infinitesimal part. -/
theorem common_axis_slopes (ha : a ≠ 0) (hd : X a h * d = n + b*M*a^2)
    (hp : axis a U V (jet a d) = 0)
    (hm : axis a U V (jet (-a) d) = 0) :
    d = 0 ∧ n + b*M*a^2 = 0 ∧
    slope M a h n b (jet a d) = jet (-2*a*X a h) (4*b*M*a^2) ∧
    slope M a h n b (jet (-a) d) = jet (2*a*X a h) (4*b*M*a^2) := by
  obtain ⟨_, sp, ap⟩ := north_jets M a h n b d U V
  obtain ⟨_, sm, am⟩ := south_jets M a h n b d U V
  rw [ap, jet_zero] at hp
  rw [am, jet_zero] at hm
  have dz : d = 0 := by
    have hz : a*d = 0 := by linear_combination hp/4 - hm/4
    exact (mul_eq_zero.mp hz).resolve_left ha
  have hn : n+b*M*a^2 = 0 := by rw [← hd, dz, mul_zero]
  have hc : C M a h n b d = 4*b*M*a^2 := by
    unfold C
    rw [dz]
    linear_combination 2*hn
  exact ⟨dz, hn, by rw [sp, hc], by rw [sm, hc]⟩

def regular (M a h n b U V : ℝ) (p : DualNumber ℝ) : Prop :=
  angular M a h n b p = 0 ∧ axis a U V p = 0 ∧
  (jet 1 V * slope M a h n b p)^2 = jet ((2*a*X a h)^2) 0

/-- Directly from the two dual root, common circle and squared flatness
tests, prove the two charges, both frame errors and both shifts vanish. -/
theorem eliminate (hM : 0 < M) (ha : a ≠ 0) (hh : 0 ≤ h) {dN dS : ℝ}
    (hp : regular M a h n b U V (jet a dN))
    (hm : regular M a h n b U V (jet (-a) dS)) :
    n = 0 ∧ b = 0 ∧ U = 0 ∧ V = 0 ∧ dN = 0 ∧ dS = 0 := by
  obtain ⟨rp, ap, fp⟩ := hp
  obtain ⟨rm, am, fm⟩ := hm
  obtain ⟨hd, he, _⟩ := root_displacements ha hh rp rm
  subst dS
  have dz := (common_axis_slopes ha hd ap am).1
  obtain ⟨_, sp, ip⟩ := north_jets M a h n b dN U V
  obtain ⟨_, sm, im⟩ := south_jets M a h n b dN U V
  rw [ip, jet_zero] at ap
  rw [im, jet_zero] at am
  have hp0 : -2*a*X a h ≠ 0 :=
    mul_ne_zero (mul_ne_zero (by norm_num) ha) (X_pos a hh).ne'
  have hm0 : 2*a*X a h ≠ 0 :=
    mul_ne_zero (mul_ne_zero (by norm_num) ha) (X_pos a hh).ne'
  have sq : (2*a*X a h)^2 = (-2*a*X a h)^2 := by ring
  rw [sp, sq, flat_iff hp0] at fp
  rw [sm, flat_iff hm0] at fm
  have kernel : (poleMatrix M a h).mulVec ![n,b,U,V] = 0 := by
    rw [matrix_rows hd, ap, am, fp, fm]
    funext i
    fin_cases i <;> simp
  have hz : ![n,b,U,V] = (0 : Fin 4 → ℝ) := by
    apply Matrix.mulVec_injective_of_det_ne_zero (nonsingular hM ha hh)
    rw [kernel, Matrix.mulVec_zero]
  exact ⟨congrFun hz 0, congrFun hz 1, congrFun hz 2, congrFun hz 3, dz, dz⟩

end KdsKernelSeal

namespace KdsKernelSeal.HPV

/-!
Here F is the space of smooth complex symmetric two-tensors, W the
one-forms, and B the parameter tangent space. These spaces and the
operators are arbitrary, so no regularity or spectral result is assumed.
L denotes the Lie derivative along T, D the symmetrized gradient, and
G the linearized Kerr family. P is the linearization of the *gauged*
equation without the factor 2, J the gauge insertion and Y = DΥ.
-/
variable {F W B Metric : Type*} [AddCommGroup F] [AddCommGroup W]

/-- Equations (10) and (11) in HPV, 2508.06620v1, Assumption 1.2.
The argument E is the ungauged Einstein linearization DRic − Λ id. -/
def assumption12 [Module ℂ F] (E L : F → F) (D : W → F) (G : B → F) : Prop :=
  (∀ σ : ℂ, 0 ≤ σ.im → σ ≠ 0 → ∀ u, E u = 0 →
    L u + (Complex.I*σ) • u = 0 → ∃ ω, u = D ω) ∧
  (∀ k : ℕ, ∀ u, E u = 0 → L^[k] u = 0 → ∃ b ω, u = G b + D ω)

/-- The finite-dimensional source is negated with Υ. -/
def residual (Υ : Metric → W) (g gχ : Metric) (θ : W) : W := Υ g - Υ gχ - θ

theorem residual_flip (Υ : Metric → W) (g gχ : Metric) (θ : W) :
    residual (-Υ) g gχ (-θ) = -residual Υ g gχ θ := by
  simp only [residual, Pi.neg_apply, neg_sub']

theorem insertion_flip (Υ : Metric → W) (J : W →+ F) (g gχ : Metric) (θ : W) :
    (-J) (residual (-Υ) g gχ (-θ)) = J (residual Υ g gχ θ) := by
  rw [residual_flip, AddMonoidHom.neg_apply, map_neg, neg_neg]

def recover (P : F → F) (J : W →+ F) (Y : F → W) : F → F :=
  fun u => P u - J (Y u)

theorem recover_exact (E : F → F) (J : W →+ F) (Y : F → W) :
    recover (fun u => E u + J (Y u)) J Y = E := by
  funext u
  exact add_sub_cancel_right _ _

/-- This is equality on all tensors, with the same gauged operator P. -/
theorem recover_flip (P : F → F) (J : W →+ F) (Y : F → W) :
    recover P (-J) (-Y) = recover P J Y := by
  funext u
  simp only [recover, Pi.neg_apply, AddMonoidHom.neg_apply, map_neg, neg_neg]

variable [Module ℂ F]

/-- Both quantified mode statements hold for exactly the same data
after simultaneously negating the gauge functional and the insertion. -/
theorem assumption12_flip (P L : F → F) (D : W → F) (G : B → F)
    (J : W →+ F) (Y : F → W) :
    assumption12 (recover P (-J) (-Y)) L D G ↔ assumption12 (recover P J Y) L D G := by
  rw [recover_flip]

/-- When P is built from E, this is precisely the ungauged assertion. -/
theorem assumption12_ungauged (E L : F → F) (D : W → F) (G : B → F)
    (J : W →+ F) (Y : F → W) :
    assumption12 (recover (fun u => E u + J (Y u)) (-J) (-Y)) L D G ↔
      assumption12 E L D G := by
  rw [assumption12_flip, recover_exact]

/-- The two clauses are also unchanged under an independent overall
sign convention for the symmetrized gradient. -/
theorem potential_flip (E L : F → F) (D : W →+ F) (G : B → F) :
    assumption12 E L (⇑(-D)) G ↔ assumption12 E L (⇑D) G := by
  constructor
  · rintro ⟨nonzero, stationary⟩
    constructor
    · intro σ hσ hn u he hm
      obtain ⟨ω, hw⟩ := nonzero σ hσ hn u he hm
      exact ⟨-ω, by rw [map_neg]; exact hw⟩
    · intro k u he hm
      obtain ⟨b, ω, hw⟩ := stationary k u he hm
      exact ⟨b, -ω, by rw [map_neg]; exact hw⟩
  · rintro ⟨nonzero, stationary⟩
    constructor
    · intro σ hσ hn u he hm
      obtain ⟨ω, hw⟩ := nonzero σ hσ hn u he hm
      exact ⟨-ω, by rw [AddMonoidHom.neg_apply, map_neg, neg_neg]; exact hw⟩
    · intro k u he hm
      obtain ⟨b, ω, hw⟩ := stationary k u he hm
      exact ⟨b, -ω, by rw [AddMonoidHom.neg_apply, map_neg, neg_neg]; exact hw⟩

end KdsKernelSeal.HPV
