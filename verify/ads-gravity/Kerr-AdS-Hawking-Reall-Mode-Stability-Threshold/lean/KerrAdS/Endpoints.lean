module
public import KerrAdS.Exclusion
public import Mathlib.Tactic.FunProp

/-! Regular endpoint traces suffice to close both currents. -/
@[expose] public section
noncomputable section
namespace KerrAdS
open Set

structure Regular (s : Wave) (A : ℝ → ℝ) (l r : ℝ) : Prop where
  f : ContinuousOn s.f (Icc l r)
  g : ContinuousOn s.g (Icc l r)
  df : ContinuousOn (fun x => A x*s.df x) (Icc l r)
  dg : ContinuousOn (fun x => A x*s.dg x) (Icc l r)

def Vanishes (s : Wave) (x : ℝ) := s.f x = 0 ∧ s.g x = 0

structure RegularPair (a q : ℝ) (p n : Wave) : Prop where
  plus : Regular p (F a q) 0 1
  minus : Regular n (F a q) 0 1
  horp : Vanishes p 1
  horn : Vanishes n 1
  valf : p.f 0 = n.f 0
  valg : p.g 0 = n.g 0
  derf : p.df 0 = -n.df 0
  derg : p.dg 0 = -n.dg 0

structure RegularPolar (a m : ℝ) (s : Wave) : Prop where
  trace : Regular s (B a) (-1) 1
  left : Vanishes s (-1)
  right : m = 2 ∨ Vanishes s 1

variable {a q t m L u x l r : ℝ} {s p n : Wave} {A J : ℝ → ℝ}

theorem continuous_current (hs : Regular s A l r) (hj : ContinuousOn J (Icc l r)) :
    ContinuousOn (current s A J) (Icc l r) :=
  ((hs.f.mul hs.df).add (hs.g.mul hs.dg)).sub
    (hj.mul ((hs.f.pow 2).add (hs.g.pow 2)))

theorem current_zero (hs : Vanishes s x) (A J : ℝ → ℝ) :
    current s A J x = 0 := by
  simp [current,hs.1,hs.2]

def extA (a m t : ℝ) : ℝ → ℝ :=
  if t = 0 then fun _ => 0
  else if m = 1 then fun u =>
    (1-u)*(1-a*u)*(3*a*(1+u)+2*(1-a)+t) -
      (1+u)*(1-a^2*u^2)*(1-a)/2 - F₀ a m t u
  else fun u => (1-u)*(1-a*u)*(3*a*(1+u)+2*(1-a)+t) - F₀ a m t u

theorem extA_eq (hp : Polar a u) (m t : ℝ) :
    extA a m t u = angularJ a m t u := by
  have hm := hp.right
  have hpu := hp.left
  have hs := hp.s
  have hs' : 0 < 1+u*a := by rw [mul_comm u a]; exact hs
  unfold extA angularJ
  split
  · rfl
  · split
    · unfold H₁ H₀ B
      field_simp
      ring
    · unfold H₀ B
      field_simp
      ring

theorem polar_closes (h : HR a q) (reg : RegularPolar a m s) (t : ℝ) :
    Closes (current s (B a) (angularJ a m t)) (-1) 1 := by
  refine ⟨current s (B a) (extA a m t), continuous_current reg.trace ?_,?_,?_⟩
  · unfold extA F₀ B'
    split
    · exact continuousOn_const
    · split <;> fun_prop
  · rw [current_zero reg.left]
    rcases reg.right with hm|hv
    · have he : extA a m t 1 = 0 := by
        subst m
        unfold extA F₀ B' b
        split
        · rfl
        · rw [ite_eq_right (by norm_num : (2:ℝ) ≠ 1)]
          ring
      unfold current
      rw [he]
      unfold B
      ring
    · rw [current_zero hv]
  · intro u hu
    have hp : Polar a u := ⟨h.a0,h.a1,hu.1,hu.2⟩
    unfold current
    rw [extA_eq hp]

def extR (a q x : ℝ) :=
  -2*(q*(1+x+x^2)+(b a-a^2/q*x)*x^2)+2*F a q x/(1+2*x)-F' a q x

theorem extR_eq (hx : x ∈ Ioo (0:ℝ) 1) (a q : ℝ) :
    extR a q x = radialJ a q x := by
  have hp := sub_pos.mpr hx.2
  have hn : 0 < 1+2*x := by linarith [hx.1]
  unfold extR radialJ logP
  field_simp
  unfold F
  ring

theorem pair_closes (h : HR a q) (reg : RegularPair a q p n) :
    Closes (pairCurrent a q p n) 0 1 := by
  have hj : ContinuousOn (extR a q) (Icc 0 1) := by
    have hq := h.q0
    unfold extR F F'
    fun_prop (disch := first | positivity | intros x hx; linarith [hx.1])
  refine ⟨fun x => current p (F a q) (extR a q) x + current n (F a q) (extR a q) x,
    (continuous_current reg.plus hj).add (continuous_current reg.minus hj),?_,?_⟩
  · dsimp only
    rw [current_zero reg.horp,current_zero reg.horn]
    have he : extR a q 0 = 0 := by unfold extR F F'; ring
    unfold current
    rw [he,reg.valf,reg.valg,reg.derf,reg.derg]
    ring
  · intro x hx
    dsimp only
    unfold pairCurrent current
    rw [extR_eq hx]

/-- Exclusion in trace variables. The last condition records the analytic
extension of the ingoing fields after the two exceptional jets vanish. -/
theorem regularExclusion {R : ℝ} (h : HR a q)
    (hR : 0 < R) (hq : R^2 = q) (m : ℕ) (hs : t = sync a q m)
    (ang : ∀ u ∈ Ioo (-1:ℝ) 1, SolvesAt s (B a) (Vang a m t u-L) 0 u)
    (reg : RegularPolar a m s) (nz : ∃ u ∈ Ioo (-1:ℝ) 1, Live s u)
    (plus : RadialODE a q t L p) (minus : RadialODE a q t L n)
    {y y' : ℂ}
    (e₀ : ↑(F' a q 1)*y' = A₀ a q R t L*y)
    (e₁ : A₁ a q R t L*y'+A₂ a q R t*y = 0)
    (ends : y = 0 → y' = 0 → RegularPair a q p n) :
    ¬ ∃ x ∈ Ioo (0:ℝ) 1, Live p x ∨ Live n x :=
  stationaryExclusion h hR hq m hs ⟨ang,polar_closes h reg t,nz⟩ plus minus e₀ e₁
    (fun hy hy' => pair_closes h (ends hy hy'))

end KerrAdS
