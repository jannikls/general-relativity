module
public import KerrAdS.Current
public import KerrAdS.Dipole
public import KerrAdS.Horizon

/-! Stationary exclusion on the closed Hawking–Reall region from the two
divergence-form ODEs, endpoint conditions and the two horizon relations. -/
@[expose] public section
noncomputable section
namespace KerrAdS
open Set

def angularJ (a m t : ℝ) : ℝ → ℝ :=
  if t = 0 then fun _ => 0
  else if m = 1 then fun u => B a u*H₁ a t u-F₀ a m t u
  else fun u => B a u*H₀ a t u-F₀ a m t u

def floorA (a t : ℝ) := if t = 0 then 3+a^2 else offset a t

variable {a q t m L u : ℝ}

theorem floor_bounds (ha : 0 ≤ a) (hL : floorA a t ≤ L) :
    offset a t ≤ L ∧ (t = 0 → 3+a^2 ≤ L) := by
  unfold floorA at hL
  by_cases ht : t = 0
  · rw [ite_eq_left ht] at hL
    subst t
    unfold offset b
    exact ⟨by linarith, fun _ => hL⟩
  · exact ⟨by rw [ite_eq_right ht] at hL; exact hL, fun e => (ht e).elim⟩

theorem angular_barrier (h : HR a q) (hu : u ∈ Ioo (-1:ℝ) 1)
    (hm : m = 0 ∨ m = 1 ∨ 2 ≤ m) (hs : t = sync a q m) :
    ∃ J' j, angularJ a m t u = B a u*j ∧ HasDerivAt (angularJ a m t) J' u ∧
      floorA a t ≤ Vang a m t u-J'-B a u*j^2 := by
  have hp : Polar a u := ⟨h.a0,h.a1,hu.1,hu.2⟩
  have hb := hp.pos
  have hm' : 0 ≤ m := by rcases hm with he|he|he <;> linarith
  obtain ⟨ht₀,ht₁⟩ := sync_range h hm'
  rw [← hs] at ht₀ ht₁
  unfold angularJ floorA
  by_cases ht : t = 0
  · rw [ite_eq_left ht,ite_eq_left ht]
    have hz := zero_spin_or_axis h (hs.symm.trans ht)
    rw [ht]
    refine ⟨0,0,by ring,hasDerivAt_const _ _,?_⟩
    linarith [axis_lower hp hz]
  rw [ite_eq_right ht,ite_eq_right ht]
  by_cases hm₁ : m = 1
  · rw [ite_eq_left hm₁]
    subst m
    refine ⟨_,ja a 1 t u (H₁ a t u),?_,deriv_fluxA (deriv_H₁ hp t) a 1 t,?_⟩
    · unfold ja
      field_simp
    · linarith only [angularCompletion hp 1 t (H₁ a t u) (H₁' a t u),
        dipole_nonneg hp ht₀ (by linarith)]
  · rw [ite_eq_right hm₁]
    have hm₂ : 2 ≤ m := by
      rcases hm with hm₀|hm'|hm'
      · rw [hm₀,zero_mul] at ht₁
        exact (ht (le_antisymm ht₁ ht₀)).elim
      · exact (hm₁ hm').elim
      · exact hm'
    refine ⟨_,ja a m t u (H₀ a t u),?_,deriv_fluxA (deriv_H₀ hp t) a m t,?_⟩
    · unfold ja
      field_simp
    · linarith only [angularCompletion hp m t (H₀ a t u) (H₀' a t u),
        H₀_nonneg hp hm₂ ht₀ ht₁]

structure AngularMode (a m t L : ℝ) (s : Wave) : Prop where
  equation : ∀ u ∈ Ioo (-1:ℝ) 1, SolvesAt s (B a) (Vang a m t u-L) 0 u
  endpoints : Closes (current s (B a) (angularJ a m t)) (-1) 1
  nonzero : ∃ u ∈ Ioo (-1:ℝ) 1, Live s u

theorem angular_estimate {s : Wave} (h : HR a q) (hm : m = 0 ∨ m = 1 ∨ 2 ≤ m)
    (hs : t = sync a q m) (ang : AngularMode a m t L s) :
    offset a t ≤ L ∧ (t = 0 → 3+a^2 ≤ L) := by
  apply floor_bounds h.a0
  by_contra! hL
  apply closed_current (p := Live s) ang.endpoints _ ang.nonzero
  intro u hu
  obtain ⟨_,_,hj,hd,hb⟩ := angular_barrier h hu hm hs
  have hp : Polar a u := ⟨h.a0,h.a1,hu.1,hu.2⟩
  exact current_rise (ang.equation u hu) hj hd hp.pos (by linarith)

def radialJ (a q x : ℝ) := F a q x*logP x-F' a q x

def pairCurrent (a q : ℝ) (p n : Wave) (x : ℝ) :=
  current p (F a q) (radialJ a q) x + current n (F a q) (radialJ a q) x

/-- The imaginary potentials play no role in the real current. -/
def RadialODE (a q t L : ℝ) (s : Wave) :=
  ∀ x ∈ Ioo (0:ℝ) 1, ∃ W, SolvesAt s (F a q) (Vrad a q t L x) W x

theorem radial_rise {s : Wave} {x : ℝ} (h : HR a q) (hL : offset a t ≤ L)
    (rad : RadialODE a q t L s) (hx : x ∈ Ioo (0:ℝ) 1) :
    Rise (current s (F a q) (radialJ a q)) x (Live s x) := by
  obtain ⟨_,he⟩ := rad x hx
  apply current_rise he (fluxR_identity h hx.1.le hx.2).symm
    (deriv_fluxR hx.1.le hx.2 a q) (F_pos h hx.1.le hx.2)
  rw [radialCompletion h hx.1.le hx.2]
  exact radial_strict h hx.1 hx.2 hL

theorem twoIdentityExclusion {s p n : Wave} (h : HR a q) (hm : m = 0 ∨ m = 1 ∨ 2 ≤ m)
    (hs : t = sync a q m) (ang : AngularMode a m t L s)
    (plus : RadialODE a q t L p) (minus : RadialODE a q t L n)
    (ends : Closes (pairCurrent a q p n) 0 1) :
    ¬ ∃ x ∈ Ioo (0:ℝ) 1, Live p x ∨ Live n x := by
  have hL := (angular_estimate h hm hs ang).1
  apply closed_current ends
  intro x hx
  exact rise_add (radial_rise h hL plus hx) (radial_rise h hL minus hx)

/-- Full algebraic and interior ODE implication, with the endpoint input
required only after the two potentially singular horizon jets vanish. -/
theorem stationaryExclusion {R : ℝ} {s p n : Wave} (h : HR a q)
    (hR : 0 < R) (hq : R^2 = q) (m : ℕ)
    (hs : t = sync a q m) (ang : AngularMode a m t L s)
    (plus : RadialODE a q t L p) (minus : RadialODE a q t L n)
    {y y' : ℂ}
    (e₀ : ↑(F' a q 1)*y' = A₀ a q R t L*y)
    (e₁ : A₁ a q R t L*y'+A₂ a q R t*y = 0)
    (ends : y = 0 → y' = 0 → Closes (pairCurrent a q p n) 0 1) :
    ¬ ∃ x ∈ Ioo (0:ℝ) 1, Live p x ∨ Live n x := by
  have hm : (m:ℝ) = 0 ∨ (m:ℝ) = 1 ∨ 2 ≤ (m:ℝ) := by
    rcases m with _|(_|k)
    · simp
    · simp
    · right; right
      simp only [Nat.cast_succ]
      have hk : 0 ≤ (k:ℝ) := by positivity
      linarith
  have ht : 0 ≤ t := hs.symm ▸ (sync_range h (show 0 ≤ (m:ℝ) by positivity)).1
  obtain ⟨hL,hz⟩ := angular_estimate h hm hs ang
  obtain ⟨hy,hy'⟩ := noPole h hR hq ht hL hz e₀ e₁
  exact twoIdentityExclusion h hm hs ang plus minus (ends hy hy')

end KerrAdS
