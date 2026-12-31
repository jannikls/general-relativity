import Mathlib.Tactic
import Mathlib.Analysis.Calculus.MeanValue

noncomputable section
namespace Mixmaster

def ric (a b c : ℝ) : ℝ := (a^2 - (b-c)^2)/2

def ham (x y z a b c : ℝ) : ℝ :=
  2*(x*y + y*z + z*x) + (a*b + b*c + c*a) - (a*a + b*b + c*c)/2

theorem firstIntegral (x y z a b c : ℝ → ℝ) (t : ℝ)
    (hx : HasDerivAt x (ric (a t) (b t) (c t)) t)
    (hy : HasDerivAt y (ric (b t) (c t) (a t)) t)
    (hz : HasDerivAt z (ric (c t) (a t) (b t)) t)
    (ha : HasDerivAt a (-2*x t*a t) t)
    (hb : HasDerivAt b (-2*y t*b t) t)
    (hc : HasDerivAt c (-2*z t*c t) t) :
    HasDerivAt (fun s => ham (x s) (y s) (z s) (a s) (b s) (c s)) 0 t := by
  have v := (((hx.mul hy).add (hy.mul hz)).add (hz.mul hx)).const_mul 2
  have w := ((ha.mul hb).add (hb.mul hc)).add (hc.mul ha)
  have u := (((ha.mul ha).add (hb.mul hb)).add (hc.mul hc)).div_const 2
  convert (v.add w).sub u using 1
  · rfl
  unfold ric
  ring

theorem invariant {U : Set ℝ} (ho : IsOpen U) (hp : IsPreconnected U)
    (H : ℝ → ℝ) (h : ∀ t ∈ U, HasDerivAt H 0 t)
    {t₀ : ℝ} (hi : t₀ ∈ U) (hz : H t₀ = 0) : ∀ t ∈ U, H t = 0 := by
  intro t ht
  have hd : DifferentiableOn ℝ H U :=
    fun s hs => (h s hs).differentiableAt.differentiableWithinAt
  exact (ho.is_const_of_deriv_eq_zero hp hd (fun s hs => (h s hs).deriv) ht hi).trans hz

theorem deletion (a b c : ℝ) (h : a = 0) : ric a b c ≤ 0 := by
  rw [h,ric]
  nlinarith [sq_nonneg (b-c)]

theorem noUpcross {x : ℝ → ℝ} {a b c t : ℝ}
    (h : HasDerivAt x (ric a b c) t) (ha : a = 0) : ¬ 0 < deriv x t := by
  rw [h.deriv]
  exact not_lt.mpr (deletion a b c ha)

def passive (B I K A D f g : ℝ) : ℝ := (B-I)*(A+f)+(K-I)*(D+g)

theorem displacement (B I K A D f g c v : ℝ) :
    passive B I K (A+c*v) (D-c*v) f g =
    passive B I K A D f g + (B-K)*c*v := by
  unfold passive
  ring

theorem clock (b i k B I K R A D f g l : ℝ)
    (tr : B+I+K = 1) (sq : B^2+I^2+K^2 = 1) (hr : 2*B = R-1)
    (hb : B-I = R*(b-i)+2*(R-1)) (hk : K-I = R*(k-i))
    (incoming : passive b i k A D f g = 0) :
    passive B I K A D (f+(B+1)*(l-2*f)) (g+(K-1)*(l-2*f)) =
      (R-1)*(l+2*A) := by
  have h : (B-I)*(B+1)+(K-I)*(K-1) = R-1 := by
    linear_combination sq - (I+1)*tr + hr
  unfold passive at *
  linear_combination (l-2*f)*h + (A+f)*hb + (D+g)*hk + R*incoming

theorem rotation (g c r u : ℝ) (hg : g ≠ 0) (hc : c ≠ 0) :
    r+g*c*u = 0 ↔ u = -r/(g*c) := by
  rw [eq_div_iff (mul_ne_zero hg hc)]
  constructor <;> intro h <;> linarith

theorem pairExit (c g h r s : ℝ) (hc : c ≠ 0) (hg : g ≠ 0) (hh : h ≠ 0) :
    ∃! v : ℝ × ℝ, r+g*c*v.2 = 0 ∧ s+h*(-c)*v.1 = 0 := by
  refine ⟨(-s/(h*(-c)), -r/(g*c)), ⟨(rotation _ _ _ _ hg hc).mpr rfl,
    (rotation _ _ _ _ hh (neg_ne_zero.mpr hc)).mpr rfl⟩, ?_⟩
  intro w hw
  exact Prod.ext ((rotation _ _ _ _ hh (neg_ne_zero.mpr hc)).mp hw.2)
    ((rotation _ _ _ _ hg hc).mp hw.1)

theorem tied (c r w : ℝ) (hc : c ≠ 0) :
    r+c*w = 0 ↔ w = -r/c := by
  simpa using rotation 1 c r w one_ne_zero hc

theorem active (a l m d b : ℝ) (hd : d = -a*l-m/2) (hb : 2*b = m) :
    b+d+a*l = 0 := by
  linarith

def cylinder {X : Type} {m : ℕ} (f : Fin m → X → ℝ) (w : Fin m → Bool) : Set X :=
  ⋂ i, {x | if w i then 232/100 < f i x else f i x < 177/100}

theorem apart {X : Type} {m : ℕ} (f : Fin m → X → ℝ)
    {w v : Fin m → Bool} (hne : w ≠ v) {x y : X}
    (hx : x ∈ cylinder f w) (hy : y ∈ cylinder f v) :
    ∃ i, 55/100 < |f i x - f i y| := by
  obtain ⟨i,hi⟩ := Function.ne_iff.mp hne
  refine ⟨i, ?_⟩
  have h := Set.mem_iInter.mp hx i
  have k := Set.mem_iInter.mp hy i
  cases a : w i <;> cases b : v i <;> simp [a,b] at hi h k
  · exact lt_of_lt_of_le (by linarith : 55/100 < -(f i x - f i y)) (neg_le_abs _)
  · exact lt_of_lt_of_le (by linarith : 55/100 < f i x - f i y) (le_abs_self _)

theorem openCoding {X : Type} [TopologicalSpace X] {m : ℕ} (f : Fin m → X → ℝ)
    (h : ∀ i, Continuous (f i)) (hw : ∀ w, (cylinder f w).Nonempty) :
    Fintype.card (Fin m → Bool) = 2^m ∧
    (∀ w, IsOpen (cylinder f w) ∧ (cylinder f w).Nonempty) ∧
    Pairwise (fun w v => Disjoint (cylinder f w) (cylinder f v)) ∧
    Function.Injective (cylinder f) := by
  have hd : Pairwise (fun w v => Disjoint (cylinder f w) (cylinder f v)) := by
    intro w v hne
    refine Set.disjoint_left.mpr ?_
    intro x hx hy
    obtain ⟨i,hi⟩ := apart f hne hx hy
    norm_num at hi
  refine ⟨by simp, fun w => ⟨?_,hw w⟩, hd, ?_⟩
  · apply isOpen_iInter_of_finite
    intro i
    cases e : w i
    · simpa [e] using isOpen_lt (h i) (continuous_const (y := (177/100:ℝ)))
    · simpa [e] using isOpen_lt (continuous_const (y := (232/100:ℝ))) (h i)
  · intro w v he
    by_contra hn
    obtain ⟨x,hx⟩ := hw w
    exact Set.disjoint_left.mp (hd hn) hx (he ▸ hx)

theorem simpleNormal (p n : Fin 3 → ℝ) (s : Function.Injective p)
    (u : ℝ) (e : ∀ i, p i*n i = u*n i) (a : ∃ i, n i ≠ 0) :
    ∃ i, n i ≠ 0 ∧ ∀ j, j ≠ i → n j = 0 := by
  obtain ⟨i,hi⟩ := a
  refine ⟨i,hi,?_⟩
  intro j hj
  by_contra h
  exact hj (s ((mul_right_cancel₀ h (e j)).trans (mul_right_cancel₀ hi (e i)).symm))

theorem nonOT (p n C : Fin 3 → ℝ) (s : Function.Injective p)
    (u : ℝ) (e : ∀ i, p i*n i = u*n i) (a : ∃ i, n i ≠ 0)
    (integrable : ∀ i, (∀ j, j ≠ i → n j = 0) → C i*n i = 0)
    (walls : ∀ i, C i ≠ 0) : False := by
  obtain ⟨i,hi,h⟩ := simpleNormal p n s u e a
  exact (mul_ne_zero (walls i) hi) (integrable i h)

theorem ixVacuum (x y z a b c : ℝ → ℝ) {U : Set ℝ}
    (ho : IsOpen U) (hp : IsPreconnected U)
    (ode : ∀ t ∈ U,
      HasDerivAt x (ric (a t) (b t) (c t)) t ∧
      HasDerivAt y (ric (b t) (c t) (a t)) t ∧
      HasDerivAt z (ric (c t) (a t) (b t)) t ∧
      HasDerivAt a (-2*x t*a t) t ∧
      HasDerivAt b (-2*y t*b t) t ∧
      HasDerivAt c (-2*z t*c t) t)
    {t₀ : ℝ} (hi : t₀ ∈ U)
    (hz : ham (x t₀) (y t₀) (z t₀) (a t₀) (b t₀) (c t₀) = 0) :
    ∀ t ∈ U, ham (x t) (y t) (z t) (a t) (b t) (c t) = 0 := by
  refine invariant ho hp (fun t => ham (x t) (y t) (z t) (a t) (b t) (c t)) ?_ hi hz
  intro t ht
  obtain ⟨hx,hy,hz',ha,hb,hc⟩ := ode t ht
  exact firstIntegral x y z a b c t hx hy hz' ha hb hc

theorem wallLaw (b i k B I K R A D f g l c v : ℝ)
    (tr : B+I+K = 1) (sq : B^2+I^2+K^2 = 1) (hr : 2*B = R-1)
    (hb : B-I = R*(b-i)+2*(R-1)) (hk : K-I = R*(k-i))
    (inc : passive b i k A D f g = 0) (gap : B-K ≠ 0) (hc : c ≠ 0) :
    passive B I K (A+c*v) (D-c*v) (f+(B+1)*(l-2*f)) (g+(K-1)*(l-2*f)) = 0 ↔
      v = -((R-1)*(l+2*A))/((B-K)*c) := by
  rw [displacement, clock b i k B I K R A D f g l tr sq hr hb hk inc]
  exact rotation _ _ _ _ gap hc

theorem eightOpen {X : Type} [TopologicalSpace X] (f : Fin 3 → X → ℝ)
    (h : ∀ i, Continuous (f i)) (centers : (Fin 3 → Bool) → X)
    (target : (Fin 3 → Bool) → Fin 3 → ℝ)
    (gap : ∀ w i, if w i then 237/100 < target w i else target w i < 174/100)
    (error : ∀ w i, |f i (centers w) - target w i| < 15/1000) :
    Fintype.card (Fin 3 → Bool) = 8 ∧
    (∀ w, IsOpen (cylinder f w) ∧ centers w ∈ cylinder f w) ∧
    Function.Injective centers ∧
    ∀ w v, w ≠ v → ∀ x ∈ cylinder f w, ∀ y ∈ cylinder f v,
      ∃ i, 55/100 < |f i x - f i y| := by
  have hc : ∀ w, centers w ∈ cylinder f w := by
    intro w
    apply Set.mem_iInter.mpr
    intro i
    have hg := gap w i
    have he := abs_lt.mp (error w i)
    cases e : w i <;> simp [e] at hg ⊢ <;> linarith
  obtain ⟨hcard,hop,hd,_⟩ := openCoding f h (fun w => ⟨centers w,hc w⟩)
  refine ⟨by norm_num [hcard], fun w => ⟨(hop w).1,hc w⟩, ?_, ?_⟩
  · intro w v eq
    by_contra hn
    have hw := hc w
    rw [eq] at hw
    exact Set.disjoint_left.mp (hd hn) hw (hc v)
  · intro w v hn x hx y hy
    exact apart f hn hx hy

theorem frobenius (n C : Fin 3 → ℝ) (B : Fin 3 → Fin 3 → ℝ)
    (coeff : ∀ i, B i i = C i)
    (tangent : ∀ i, (∀ j, j ≠ i → n j = 0) → ∑ j, B i j * n j = 0) :
    ∀ i, (∀ j, j ≠ i → n j = 0) → C i*n i = 0 := by
  intro i hi
  have h := tangent i hi
  rw [Finset.sum_eq_single i, coeff] at h
  · exact h
  · intro j _ hj
    rw [hi j hj, mul_zero]
  · simp

end Mixmaster
