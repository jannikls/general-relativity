import Prelude
namespace Love
noncomputable section
set_option maxHeartbeats 4500000
-- Covariant derivatives, represented in an associative operator algebra.
variable {A : Type} [Ring A]
def br (a k : A) := a*k-k*a
def jet₁ (x k : A) := br x k
def jet₂ (x k t : A) := br (jet₁ x k) k + br x t
def jet₃ (x k t u : A) := br (jet₂ x k t) k + 2 * br (jet₁ x k) t + br x u
def curv₂ (a b k t : A) :=
  br (jet₂ a k t) b + 2 * br (jet₁ a k) (jet₁ b k) + br a (jet₂ b k t)
def curv₃ (a b k t u : A) :=
  br (jet₃ a k t u) b + 3 * br (jet₂ a k t) (jet₁ b k) +
  3 * br (jet₁ a k) (jet₂ b k t) + br a (jet₃ b k t u)
theorem jacobi (a b k : A) :
    br (jet₁ a k) b + br a (jet₁ b k) = jet₁ (br a b) k := by
  have exactJet : br (jet₁ a k) b + br a (jet₁ b k) = jet₁ (br a b) k := by
    unfold jet₁ br
    noncomm_ring
  exact exactJet
theorem second_dressing (a b k t : A) :
    curv₂ a b k t = jet₂ (br a b) k t := by
  have exactJet : curv₂ a b k t = jet₂ (br a b) k t := by
    unfold curv₂ jet₂ jet₁ br
    noncomm_ring
  exact exactJet
theorem third_dressing (a b k t u : A) :
    curv₃ a b k t u = jet₃ (br a b) k t u := by
  have exactJet : curv₃ a b k t u = jet₃ (br a b) k t u := by
    unfold curv₃ jet₃ jet₂ jet₁ br
    noncomm_ring
  exact exactJet
-- k,t,u are the real projections of the transported Hamiltonian and its
-- first two derivatives. The alternative expression controls mode support.
theorem upper_modes (a X k t u : A) (hx : br a X = 0) :
    jet₃ a k t u =
    -(br (jet₂ a k t) (X-k) + 2*br (jet₁ a k) (jet₁ X k-t) +
      br a (jet₂ X k t-u)) := by
  have H := second_dressing a X k t
  rw [hx] at H
  simp [jet₂, jet₁, br] at H
  unfold jet₃ jet₂ jet₁ br
  rw [← sub_eq_zero]
  unfold curv₂ jet₂ jet₁ br at H
  convert H using 1
  noncomm_ring
structure Seed (A : Type) [Ring A] where
  a : A
  b : A
  x : A
  realPart : A → A
  flat : br a b = 0
  horizontal₁ : br a x = 0
  horizontal₂ : br b x = 0
def residual (s : Seed A) :=
  let k := s.realPart s.x
  let t := s.realPart (jet₁ s.x k)
  let u := s.realPart (jet₂ s.x k t)
  curv₃ s.a s.b k t u
theorem toda_cubic_unobstructed (s : Seed A) (test : A →+ ℂ) :
    test (residual s) = 0 := by
  unfold residual
  dsimp only
  rw [third_dressing, s.flat]
  simp [jet₃, jet₂, jet₁, br]
-- The two endpoint fluxes of a polynomial radial solution.
open Polynomial
def flux (t v : ℂ[X]) := (X^2-1)*(t * derivative v - derivative t * v)
theorem boundary (t v : ℂ[X]) :
    eval 1 (flux t v) - eval (-1) (flux t v) = 0 := by
  simp [flux]
abbrev Poly := ℂ[X]
def p : Poly := X^2-1
def eigen (n : ℕ) : Poly := (n : Poly)*(n+1)
-- Factorial-scaled Legendre polynomials.
def P : ℕ → Poly
  | 0 => 1
  | n+1 => ((n : Poly)+1)*X*P n + p*derivative (P n)
theorem legendre (n : ℕ) :
    derivative (p * derivative (P n)) = eigen n * P n := by
  induction n with
  | zero => simp [P,eigen]
  | succ n ih =>
    rw [P, map_add, ih]
    unfold eigen p at *
    push_cast
    simp [derivative_mul] at *
    linear_combination ((n : Poly)+1)*X * ih
def tide (n : ℕ) := p * derivative (derivative (P n))
theorem tide_eq (n : ℕ) :
    derivative (p * derivative (tide n)) = eigen n * tide n + 4*derivative (derivative (P n)) := by
  have H := congrArg (fun y : Poly => derivative (derivative y)) (legendre n)
  unfold tide eigen p at *
  simp [derivative_mul] at *
  linear_combination (X^2-1) * H
structure Moment where
  av : Poly →+ ℂ
  ftc : ∀ F, av (derivative F) = eval 1 F - eval (-1) F
def op (n : ℕ) (g : Poly) :=
  derivative (p * derivative (p*g)) - eigen n * (p*g) - 4*g
theorem lagrange (n : ℕ) (g : Poly) :
    tide n * op n g = derivative (flux (tide n) (p*g)) := by
  have H := tide_eq n
  unfold op flux tide p at *
  simp only [derivative_mul, map_sub] at *
  linear_combination (X^2-1)*g * H
theorem source_integral (n : ℕ) (g : Poly) (m : Moment) :
    m.av (tide n * op n g) = 0 := by
  rw [lagrange, m.ftc, boundary]
-- Projected Toda recurrence. v is the cubic coefficient, G the projected
-- nonlinear exponential coefficient. The curvature supplies the residual.
def todaEq (n : ℕ) (v G : Poly) :=
  derivative (derivative (p*(v+G))) - eigen n*v
def primitive (n : ℕ) (v G : Poly) :=
  p*derivative (P n)*derivative (p*(v+G)) -
    derivative (p*derivative (P n)) * (p*(v+G))
theorem projected (n : ℕ) (v G : Poly) :
    derivative (primitive n v G) =
    p*derivative (P n)*(todaEq n v G - eigen n*G) := by
  have H := congrArg (fun y : Poly => derivative y) (legendre n)
  unfold primitive todaEq eigen p at *
  simp only [derivative_mul, map_add, map_sub, derivative_natCast, derivative_one] at *
  linear_combination -((X^2-1)*(v+G))*H
theorem toda_resonance (s : Seed A) (project : A →+ Poly)
    (n : ℕ) (v G : Poly) (m : Moment)
    (he : todaEq n v G = project (residual s)) :
    m.av (p * derivative (P n) * (eigen n*G)) = 0 := by
  have hz : residual s = 0 := by
    unfold residual
    dsimp only
    rw [third_dressing, s.flat]
    simp [jet₃, jet₂, jet₁, br]
  have z := m.ftc (primitive n v G)
  rw [projected, he, hz, map_zero, zero_sub, mul_neg, map_neg] at z
  simp [primitive, p] at z
  exact z
-- Local Toda to Ernst reduction, including the radial Ricci identity.
theorem ricci (U V g f : ℂ) (hf : f ≠ 0) :
    -f*((V+g^2/2)/f-(U+g)*g/f)-((U+g)/f)^2*f^2/2 = -V-U^2/2 := by
  field_simp
  ring
theorem toda_flat (u v r s d : ℂ) (h₁ : u = r) (h₂ : v = -s)
    (h₀ : r-s = d) : u+v-d = 0 := by
  linear_combination h₁+h₂+h₀
abbrev Ranks := Fin 4 → ℕ
abbrev Hel := Fin 4 → Bool
def plus (e : Hel) : ℕ := ∑ i, if e i then 1 else 0
def wave (e : Hel) (z : Fin 4 → Bool → ℂ) := ∏ i, z i (e i)
def phase (θ : ℝ) (b : Bool) : ℂ :=
  if b then Complex.exp (θ*Complex.I) else Complex.exp (-(θ*Complex.I))
def rotate (θ : ℝ) (z : Fin 4 → Bool → ℂ) := fun i b => phase θ b * z i b
theorem neutral (θ : ℝ) (e : Hel) (z : Fin 4 → Bool → ℂ) (he : plus e = 2) :
    wave e (rotate θ z) = wave e z := by
  unfold wave rotate
  rw [Finset.prod_mul_distrib]
  have hp : (∏ i, phase θ (e i)) = 1 := by
    simp only [Fin.prod_univ_four, phase]
    simp only [plus, Fin.sum_univ_four] at he
    cases h0 : e 0 <;> cases h1 : e 1 <;> cases h2 : e 2 <;> cases h3 : e 3 <;>
      simp [h0,h1,h2,h3] at he ⊢ <;> rw [← Complex.exp_add, ← Complex.exp_add, ← Complex.exp_add] <;>
      convert Complex.exp_zero using 2 <;> ring
  rw [hp,one_mul]
structure Channel (A : Type) [Ring A] where
  seed : Ranks → Hel → Seed A
  projection : Ranks → Hel → (A →+ ℂ)
  radial : Ranks → Hel → ℂ[X]
  moment : Moment
  testLeg : Hel → Fin 4
  transverse : Ranks → Hel → ℂ
def coupling (c : Channel A) (l : Ranks) (e : Hel) : ℂ :=
  if plus e = 2 then c.transverse l e else
    let n := l (c.testLeg e)
    c.projection l e (residual (c.seed l e)) + c.moment.av (tide n * op n (c.radial l e))
def quartic (c : Channel A) (l : Ranks) (z : Fin 4 → Bool → ℂ) :=
  ∑ e : Hel, coupling c l e * wave e z
theorem continuous_duality (c : Channel A) (l : Ranks) (θ : ℝ) (z : Fin 4 → Bool → ℂ) :
    quartic c l (rotate θ z) = quartic c l z := by
  apply Finset.sum_congr rfl
  intro e _
  by_cases h : plus e = 2
  · rw [neutral θ e z h]
  · simp only [coupling, ite_eq_right h, toda_cubic_unobstructed, source_integral, add_zero, zero_mul]
end
end Love
