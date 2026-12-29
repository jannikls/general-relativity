module
public import KerrAdS.TheoremA
public import Mathlib.Analysis.InnerProductSpace.l2Space

/-! Reconstruction on a full angular Hilbert space, one stationary time
slice at a time. Neither radial coefficient is assumed to be nonzero. -/
@[expose] public section
noncomputable section
namespace KerrAdS
open Set
open scoped ComplexConjugate

variable {E : Type*} [NormedAddCommGroup E] [InnerProductSpace ℂ E]

/-- Every orthogonal coefficient may vanish. Parseval then forces the field to vanish. -/
theorem parseval_zero {ι : Type*} (e : HilbertBasis ι ℂ E) {v : E}
    (hv : ∀ i, inner ℂ (e i) v = 0) : v = 0 := by
  have ht := e.hasSum_norm_inner_sq v
  have hz : HasSum (fun i : ι => ‖inner ℂ (e i) v‖ ^ 2) (0 : ℝ) := by
    simpa only [hv,norm_zero,zero_pow (by decide : (2:ℕ) ≠ 0)] using
      (hasSum_zero (β := ι) (α := ℝ))
  have hs : ‖v‖ ^ 2 = 0 := ht.unique hz
  exact norm_eq_zero.mp (sq_eq_zero_iff.mp hs)

def signedValue (k : ℤ) (p : Wave) (x : ℝ) : ℂ :=
  let v : ℂ := ⟨p.f x,p.g x⟩
  if k < 0 then conj v else v

theorem signed_zero (k : ℤ) {p : Wave} {x : ℝ} (hz : ¬ Live p x) :
    signedValue k p x = 0 := by
  unfold Live at hz
  push Not at hz
  have he : (⟨p.f x,p.g x⟩ : ℂ) = 0 := Complex.ext hz.1 hz.2
  simp [signedValue,he]

def angularValue (S : Wave) (u : Ioo (-1:ℝ) 1) : ℂ := ⟨S.f u,S.g u⟩

/-- All signed azimuths and all angular indices. The lifting operation
inserts the azimuthal factor and undoes reflection for negative azimuth.
Only its action on the zero function and the regular modes is needed. -/
structure Spectrum (a q : ℝ) (E : Type*) [NormedAddCommGroup E] [InnerProductSpace ℂ E] where
  basis : HilbertBasis (ℤ × ℕ) ℂ E
  lift : ℤ → (Ioo (-1:ℝ) 1 → ℂ) → E
  lift_zero : ∀ k, lift k 0 = 0
  L : ℤ × ℕ → ℝ
  S : ℤ × ℕ → Wave
  realizes : ∀ i, lift i.1 (angularValue (S i)) = basis i
  angular : ∀ i, ∀ u ∈ Ioo (-1:ℝ) 1, SolvesAt (S i) (B a)
    (Vang a i.1.natAbs (sync a q i.1.natAbs) u-L i) 0 u
  polar : ∀ i, RegularPolar a i.1.natAbs (S i)

variable {a q R : ℝ}

/-- The angular nontriviality required by separatedA follows from normalization. -/
theorem Spectrum.angular_nz (e : Spectrum a q E) (i : ℤ × ℕ) :
    ∃ u ∈ Ioo (-1:ℝ) 1, Live (e.S i) u := by
  by_contra hn
  have he : angularValue (e.S i) = 0 := by
    funext u
    have hz : ¬ Live (e.S i) u := fun h => hn ⟨u,u.property,h⟩
    unfold Live at hz
    push Not at hz
    exact Complex.ext hz.1 hz.2
  have hnorm := e.basis.orthonormal.1 i
  rw [← e.realizes i,he,e.lift_zero,norm_zero] at hnorm
  exact zero_ne_one hnorm

/-- Both radial waves are genuine basis coefficients of the slice.
They are allowed to vanish. -/
structure Projected (R : ℝ) (e : Spectrum a q E)
    (vPlus vMinus : ℝ → E) (i : ℤ × ℕ) where
  w : Profile
  n : Wave
  plus : Profile.Ingoing a q R (sync a q i.1.natAbs) (e.L i) w
  minus : RadialODE a q (sync a q i.1.natAbs) (e.L i) n
  trace : Regular n (F a q) 0 1
  horizon : Vanishes n 1
  boundary : Matches (Profile.wave a q R (sync a q i.1.natAbs) w) n
  coeffPlus : ∀ x ∈ Ioo (0:ℝ) 1, inner ℂ (e.basis i) (vPlus x) =
    signedValue i.1 (Profile.wave a q R (sync a q i.1.natAbs) w) x
  coeffMinus : ∀ x ∈ Ioo (0:ℝ) 1, inner ℂ (e.basis i) (vMinus x) = signedValue i.1 n x

/-- All projections on a slice, including zero projections, are covered.
There is no radial nonvanishing hypothesis. -/
theorem projectedA (h : HR a q) (hR : 0 < R) (hq : R^2 = q)
    (e : Spectrum a q E) (vPlus vMinus : ℝ → E)
    (modes : ∀ i, Projected R e vPlus vMinus i) :
    ∀ x ∈ Ioo (0:ℝ) 1, vPlus x = 0 ∧ vMinus x = 0 := by
  intro x hx
  have both (i : ℤ × ℕ) :
      inner ℂ (e.basis i) (vPlus x) = 0 ∧ inner ℂ (e.basis i) (vMinus x) = 0 := by
    let r := modes i
    have hz := separatedA h hR hq i.1.natAbs rfl (e.angular i) (e.polar i) (e.angular_nz i)
      r.plus r.minus r.trace r.horizon r.boundary
    rw [r.coeffPlus x hx,r.coeffMinus x hx]
    exact ⟨signed_zero _ (fun hPlus => hz ⟨x,hx,Or.inl hPlus⟩),
      signed_zero _ (fun hMinus => hz ⟨x,hx,Or.inr hMinus⟩)⟩
  exact ⟨parseval_zero e.basis (fun i => (both i).1),parseval_zero e.basis (fun i => (both i).2)⟩

end KerrAdS
