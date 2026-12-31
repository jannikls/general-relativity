module
public import Mathlib.Tactic.Ring
public import Mathlib.Tactic.Linarith
public import Mathlib.Tactic.FieldSimp
public import Mathlib.Tactic.Positivity
public import Mathlib.Tactic.NormNum
public import Mathlib.Analysis.SpecialFunctions.Pow.Asymptotics
public import Mathlib.Analysis.Complex.Trigonometric
public import Mathlib.Analysis.SpecialFunctions.ExpDeriv
public import Mathlib.Algebra.Module.LinearMap.Basic

@[expose] public section
noncomputable section
namespace Stability
open Filter Topology

/- Jet algebra. Each real identity can be used separately on real and imaginary parts.
   The first two equalities contract one divergence component at a time,
   after the commutator replaces div grad by grad div + Ric. -/
theorem row_one (box ric gd damp F grad v μ ell lam : ℝ) :
    2 * (-(box + gd + ric)/2 + gd/2 + lam*damp)
      - 4*F*(-grad + μ*v*ell)
    = -(box+ric) + 2*lam*damp + 4*F*(grad - μ*v*ell) := by
  ring

theorem row_two (box d ell Vl μ : ℝ) :
    -(box - μ*(d*ell + Vl)) = -box + μ*(Vl + d*ell) := by
  ring

/- Coefficient of v, multiplied by z. In the spatial row the terms come
   from the two symmetric v factors and the trace correction. -/
theorem split_time (z d u Vu divw : ℝ) (hz : z ≠ 0) :
    z*(d*(u/z) + Vu/z + (Vu/z + d*(u/z) + divw) - z^2*(Vu/z)) =
      (2-z^2)*Vu + 2*d*u + z*divw := by
  field_simp [hz]
  ring

theorem split_space (z d w Vw Ww Du : ℝ) :
    d*w + Vw + Ww + z^2*(Du/z) = Vw + (d*w + Ww) + z*Du := by
  field_simp
  ring

/- The covector symbol pairs symmetrically. a,b,c are spatial slots. -/
def flux (z v a b c u x y r : ℝ) :=
  v*((2-z^2)*u^2 + x^2+y^2+r^2) + 2*z*u*(a*x+b*y+c*r)

theorem symbol_symm (z v a b c u x y r U X Y R : ℝ) :
    ((2-z^2)*v*u+z*(a*x+b*y+c*r))*U
      +(v*x+z*a*u)*X+(v*y+z*b*u)*Y+(v*r+z*c*u)*R =
    ((2-z^2)*v*U+z*(a*X+b*Y+c*R))*u
      +(v*X+z*a*U)*x+(v*Y+z*b*U)*y+(v*R+z*c*U)*r := by
  ring

theorem flux_form (z v a b c u x y r : ℝ) :
    ((2-z^2)*v*u+z*(a*x+b*y+c*r))*u
      +(v*x+z*a*u)*x+(v*y+z*b*u)*y+(v*r+z*c*u)*r =
      flux z v a b c u x y r := by
  unfold flux
  ring

/- W is diagonal in the chosen spatial basis at a point. dw is div w,
   dx,dy,dr are components of D u; X,Y,R are components of D_V w. -/
theorem split_dissipation (z d a b c u x y r Vu X Y R dx dy dr dw : ℝ) :
    ((2-z^2)*Vu+2*d*u+z*dw)*u +
      (X+(d+a)*x+z*dx)*x + (Y+(d+b)*y+z*dy)*y + (R+(d+c)*r+z*dr)*r =
    (d*((2-z^2)*u^2+x^2+y^2+r^2)
      +2*((2-z^2)*u*Vu+x*X+y*Y+r*R)
      +2*z*(u*dw+x*dx+y*dy+r*dr))/2
    + ((1+z^2/2)*d*u^2 + (d/2+a)*x^2 + (d/2+b)*y^2 + (d/2+c)*r^2) := by
  ring

theorem scalar_dissipation (d u Vu : ℝ) :
    (Vu+d*u)*u = (d*u^2+2*u*Vu)/2+d/2*u^2 := by
  ring

theorem polar_rotation (s ω b x y r : ℝ) :
    (s*x-ω*y)*x+(ω*x+s*y)*y+b*r*r = s*x^2+s*y^2+b*r^2 := by
  ring

theorem radial_gap (b l A : ℝ) (hb : 0 ≤ b) (hA : 0 < A)
    (hlo : 719/1000 < b^2 * A^2) (hhi : 16*l^2 * A^2 < 715/1000) :
    4*l < b := by
  by_contra! h
  have hh : b^2 ≤ (4*l)^2 := by nlinarith
  linarith [mul_le_mul_of_nonneg_right hh (pow_nonneg hA.le 2)]

/- s is either +l or -l. This includes both polar summands in d.
   The spatial quadratic has two independent angular slots. -/
theorem orbit_bound (b l s z u x y r : ℝ) (hl : 0 ≤ l) (hs : s = l ∨ s = -l)
    (hb : 4*l < b) :
    let d := b+s+s
    let m := (b-4*l)/2
    0 < m ∧ m ≤ d/2 ∧
    m*(u^2+x^2+y^2+r^2) ≤
      (1+z^2/2)*d*u^2 + (d/2+s)*x^2 + (d/2+s)*y^2 + (d/2+b)*r^2 := by
  dsimp only
  have h : -l ≤ s := by rcases hs with h|h <;> linarith
  have hd : 0 ≤ b+s+s := by linarith
  have hu : (b-4*l)/2 ≤ (1+z^2/2)*(b+s+s) := by
    linarith [mul_nonneg (sq_nonneg z) hd]
  have hw : (b-4*l)/2 ≤ (b+s+s)/2+s := by linarith
  have hr : (b-4*l)/2 ≤ (b+s+s)/2+b := by linarith
  refine ⟨by linarith, by linarith, ?_⟩
  linarith only [mul_le_mul_of_nonneg_right hu (sq_nonneg u),
    mul_le_mul_of_nonneg_right hw (sq_nonneg x), mul_le_mul_of_nonneg_right hw (sq_nonneg y),
    mul_le_mul_of_nonneg_right hr (sq_nonneg r)]

/- The spatial linear term in the escape function is -cos θ. -/
theorem escape (r r₀ A B a s h ρ : ℝ)
    (hA : 0 < A) (hB : 0 < B) (ha : 0 < a) (hh : 0 < h) (hρ : 0 < ρ) :
    0 ≤ 2*(r-r₀)*(A*((r-r₀)*B)/ρ) + s*(a*s*h/ρ) ∧
    (2*(r-r₀)*(A*((r-r₀)*B)/ρ) + s*(a*s*h/ρ) = 0 ↔ r = r₀ ∧ s = 0) := by
  have e : 2*(r-r₀)*(A*((r-r₀)*B)/ρ) + s*(a*s*h/ρ) =
      (2*A*B/ρ)*(r-r₀)^2 + (a*h/ρ)*s^2 := by ring
  rw [e]
  have hx : 0 < 2*A*B/ρ := by positivity
  have hy : 0 < a*h/ρ := by positivity
  refine ⟨by positivity, ⟨fun h₀ => ?_, ?_⟩⟩
  · have h₁ := mul_nonneg hx.le (sq_nonneg (r-r₀))
    have h₂ := mul_nonneg hy.le (sq_nonneg s)
    have h₃ : (r-r₀)^2 = 0 :=
      (mul_eq_zero.mp (show (2*A*B/ρ)*(r-r₀)^2 = 0 by linarith)).resolve_left hx.ne'
    have h₄ : s^2 = 0 :=
      (mul_eq_zero.mp (show (a*h/ρ)*s^2 = 0 by linarith)).resolve_left hy.ne'
    constructor <;> nlinarith
  · rintro ⟨rfl,rfl⟩
    simp

/- Quantitative bulk witness after multiplication by ρ²/A.
   Use u,r,x,y for magnitudes. M is the spatial norm. -/
theorem global_bulk (s u r x y M : ℝ) (hM : M^2 = r^2+x^2+y^2) (hs : s^2 ≤ 1) :
    272/100000*(u^2+r^2+x^2+y^2) ≤
      1/4*u^2 + 7/10*r^2 + (2721/1000000+30*s^2)*(x^2+y^2)
      - 1/2*s*r*y - 2*(1/2^16)*(1+250*s)*u*M := by
  linarith only [hM, congrArg (fun t => s^2*t) hM,
    mul_le_mul_of_nonneg_right hs (sq_nonneg r),
    sq_nonneg (r-s*y), sq_nonneg (u-10/2^16*M), sq_nonneg (u-2500/2^16*s*M),
    sq_nonneg u, sq_nonneg r, sq_nonneg x, sq_nonneg y,
    sq_nonneg (s*x), sq_nonneg (s*y)]

theorem weight400 (m K divJ Jdf Jdt : ℝ) :
    m*(divJ/2+K) =
      (m*divJ + m*(-400*Jdf+2*(1/2^16)*Jdt))/2 + m*(K+200*Jdf-Jdt/65536) := by
  ring

/- Product-rule conversion of the current for a fixed positive m.
   Jdf and Jdt are J paired with df and dt_* respectively. -/
theorem weight_identity (m K divJ N Jdf q Jdt : ℝ) :
    m*(divJ/2+K) =
      (m*divJ + m*(-N*Jdf+2*q*Jdt))/2 + m*(K+N*Jdf/2-q*Jdt) := by
  ring

theorem weight_derivative (f t N q : ℝ) :
    HasDerivAt (fun s => Real.exp (-N*f+2*q*s)) (Real.exp (-N*f+2*q*t)*(2*q)) t := by
  simpa using (((hasDerivAt_id' t).const_mul (2*q)).const_add (-N*f)).exp

theorem outward_energy (n r t x y w : ℝ) (hr : 0 ≤ r) :
    (n-r)/2*(t^2+x^2+y^2+w^2) ≤
      n/2*(-t^2+x^2+y^2+w^2) - (-n*t+r*x)*t := by
  linarith only [mul_nonneg hr (sq_nonneg (t-x)),
    mul_nonneg hr (sq_nonneg y), mul_nonneg hr (sq_nonneg w)]

/- Quantitative S4 bounds. Rotate the spatial normal into the first
   spatial axis, whose covector component we call b. -/
theorem face_symbol (a b z u x y r : ℝ) (hb : 0 ≤ b) (ha : b ≤ a)
    (hz : 0 ≤ z) (hz' : z ≤ 1/4) :
    3*a/4*(u^2+x^2+y^2+r^2) ≤ flux z a b 0 0 u x y r := by
  have ha' : 0 ≤ a := by linarith
  have h : 0 ≤ a/4-z*b := by nlinarith
  have hu : 0 ≤ a*(1-z^2) := mul_nonneg ha' (by nlinarith)
  unfold flux
  linarith only [mul_nonneg (mul_nonneg hz hb) (sq_nonneg (u+x)),
    mul_nonneg h (sq_nonneg u), mul_nonneg h (sq_nonneg x),
    mul_nonneg ha' (sq_nonneg y), mul_nonneg ha' (sq_nonneg r),
    mul_nonneg hu (sq_nonneg u)]

/- Scalar coefficient identity, polarized for symmetric D and A₁.
   p denotes the remaining transverse action. -/
theorem null_identity (d a t x y w p : ℝ) :
    (d+a)/2*(-t^2+x^2+y^2+w^2) - (-t+x)*(d*t+a*x+p) =
    (d-a)/2*(t-x)^2+(d+a)/2*(y^2+w^2)+(t-x)*p := by
  ring

/- Here t,x,y,w and j are norms, j = |T-X₁|. -/
theorem timelike_lower (t x y w z : ℝ) (ht : 0 ≤ t) (hx : 0 ≤ x)
    (hy : 0 ≤ y) (hw : 0 ≤ w) (hz : z ≤ 1/4) :
    (t^2+x^2+y^2+w^2)/4 ≤
      (t^2+x^2+y^2+w^2)/2 - z*t*(x+y+w) := by
  linarith only [mul_le_mul_of_nonneg_right hz
    (mul_nonneg ht (show 0 ≤ x+y+w by positivity)), sq_nonneg t, sq_nonneg (t-2*x),
    sq_nonneg (t-2*y), sq_nonneg (t-2*w)]

theorem null_lower (j y w z : ℝ) (hj : 0 ≤ j) (hy : 0 ≤ y) (hw : 0 ≤ w)
    (hz : z ≤ 1/4) :
    0 ≤ (1-z)/2*(j^2+y^2+w^2) - z*j*(y+w) := by
  linarith only [mul_le_mul_of_nonneg_right hz
    (mul_nonneg hj (show 0 ≤ y+w by positivity)),
    mul_le_mul_of_nonneg_right hz (show 0 ≤ j^2+y^2+w^2 by positivity),
    sq_nonneg (j-y), sq_nonneg (j-w), sq_nonneg j, sq_nonneg y, sq_nonneg w]

theorem face_interpolation (a b S E₀ E₁ : ℝ) (hb : 0 ≤ b) (ha : b ≤ a)
    (h₀ : S/4 ≤ E₀) (h₁ : 0 ≤ E₁) :
    (a-b)*S/4 ≤ a*E₀+b*(E₁-E₀) := by
  linarith only [mul_le_mul_of_nonneg_left h₀ (sub_nonneg.mpr ha), mul_nonneg hb h₁]

/- S5 per row. n independent slots contribute their sum x with x² ≤ n*S.
   For an angular or radial row n=1, D=1. For the time row n=3, D=2-z². -/
theorem row_determinants (z : ℝ) (hz : 0 ≤ z) (h : z ≤ 1/4) :
    8*(1+2*1*z^2) ≤ 9*(1:ℝ)^2 ∧ 8*(1+2*3*z^2) ≤ 9*(2-z^2)^2 := by
  have h' : z^2 ≤ 1/16 := by nlinarith
  constructor <;> nlinarith [sq_nonneg (z^2)]

theorem principal_row (n D z t S x : ℝ) (hn : 0 < n) (hx : x^2 ≤ n*S)
    (hd : 8*(1+2*n*z^2) ≤ 9*D^2) :
    (t^2+S)/4+t^2/12 ≤ -t^2+S+3/2*(D*t+z*x)^2 := by
  have hp : 0 < 1+2*n*z^2 := by positivity
  apply le_of_mul_le_mul_left _ (mul_pos hn hp)
  linarith only [mul_le_mul_of_nonneg_left hx hp.le,
    mul_le_mul_of_nonneg_right hd (mul_nonneg hn.le (sq_nonneg t)),
    sq_nonneg ((1+2*n*z^2)*x+2*n*z*D*t)]

theorem principal_control (t s : ℝ) (hs : 0 ≤ s) :
    (t^2+s)/2 ≤ -t^2+s + 3/2*t^2 := by
  linarith

theorem lower_order_cost (a b : ℝ) :
    a^2/2-b^2 ≤ (a+b)^2 := by
  linarith [sq_nonneg (a+2*b)]

/- The numerical inputs for the next bounds are supplied by damping.cpp. -/
theorem bulk_cost (x y : ℝ) :
    1/10*x^2 + y^2 ≤
      (1/4-(1/10^8)*10^6)*x^2 +
      ((272/100000)*10^16-10^12-(1/10^8)*10^13-3*8^2)*y^2 -
      (300000+(1/10^8)*4*10^12)*x*y := by
  linarith only [sq_nonneg (x-1700000*y), sq_nonneg x, sq_nonneg y]

theorem outgoing_cost (x y : ℝ) :
    5/10^14*x^2 + y^2 ≤
      (12/10^6)*(1/10^8)*x^2 + (1/5)*10^16*y^2 -
      (1+8/10^8)*x*y := by
  linarith only [sq_nonneg (x-10^13*y), sq_nonneg x, sq_nonneg y]

theorem rate_budget :
    (3:ℝ) < 10^16*(1/10^8) ∧
    2*(1+9/10^8+3*10^16/2)/(5/10^14) < (10:ℝ)^30 ∧
    ((1+11/10^8)/(5/10^14))^2 < (10:ℝ)^30 ∧
    2*10^30+32*10^2*(1+(10^16)^2)*(10^30)^2 < (10:ℝ)^96 := by
  norm_num

theorem data_order (b n d D : ℕ) (hb : b = 64) (hn : n = b+6)
    (hd : d = n+2) (hD : D = 16*d^2+43*d+24) :
    d = 72 ∧ D = 86064 ∧ D+4 = 86068 ∧ 65*d ≤ D := by
  subst b n d D
  norm_num

theorem smoothing_start (d : ℝ) (hd : 0 < d) :
    (11*d-64*d)/3 < -(3/2)*(10*d) ∧ 4*d-2*(10*d) < -(3/2)*(10*d) := by
  constructor <;> linarith

theorem smoothing_step (s d b : ℝ) (hd : 0 < d) (hb : 10*d ≤ b) (hs : 6*b-d ≤ s) :
    (11*d-s)/3 ≤ 4*d-2*b ∧
    4*b/3-8*d/3-8*d = 4/3*(b-8*d) ∧ b < 4*b/3-8*d/3 := by
  constructor
  · linarith
  constructor
  · ring
  · linarith

/- S15. The first estimate retains the scalar derivative as part of Es.
   Ic, Is and Gc, Gs are squared incoming and forcing norms. -/
theorem coupling_cost (M μ x u : ℝ) :
    (4*M*(x+μ*u))^2 ≤ 16*M^2*(1+μ^2)*(x^2+u^2) := by
  linarith only [sq_nonneg (M*(μ*x-u))]

theorem triangular_estimate (Ec Es Ic Is Gc Gs R M μ : ℝ)
    (hi : 0 ≤ Ic) (hj : 0 ≤ Is) (hc : 0 ≤ Gc) (hs : 0 ≤ Gs) (hr : 0 ≤ R)
    (scalar : Es ≤ R*(Is+Gs))
    (form : Ec ≤ R*(Ic+2*Gc+32*M^2*(1+μ^2)*Es)) :
    Ec+Es ≤ (2*R+32*M^2*(1+μ^2)*R^2)*(Ic+Is+Gc+Gs) := by
  have hm : 0 ≤ 32*M^2*(1+μ^2) := by positivity
  linarith only [scalar, form, mul_nonneg hr hi, mul_nonneg hr hj, mul_nonneg hr hs,
    mul_nonneg (mul_nonneg hm (sq_nonneg R)) (add_nonneg hi hc),
    mul_le_mul_of_nonneg_left scalar (mul_nonneg hr hm)]

/- The incoming sign uses exp(-i σ t) evaluated at t = -T. -/
theorem fourier_weight (σ : ℂ) (q T : ℝ) :
    Real.exp (2*q*(-T))*‖Complex.exp (-Complex.I*σ*(-(T:ℂ)))‖^2 =
      Real.exp (-(2*(q+σ.im))*T) := by
  rw [Complex.norm_exp, sq, ← Real.exp_add, ← Real.exp_add]
  congr 1
  simp [Complex.mul_re, Complex.mul_im]
  ring

def tailBound (σ : ℂ) (q K : ℝ) (j : ℕ) (T : ℝ) :=
  K*(T^j*(Real.exp (2*q*(-T))*‖Complex.exp (-Complex.I*σ*(-(T:ℂ)))‖^2))

theorem polynomial_limit (σ : ℂ) (q K : ℝ) (j : ℕ) (hσ : -q < σ.im) :
    Tendsto (tailBound σ q K j) atTop (𝓝 0) := by
  have hp : 0 < 2*(q+σ.im) := by linarith
  have h := tendsto_rpow_mul_exp_neg_mul_atTop_nhds_zero (j:ℝ) _ hp
  unfold tailBound
  simpa only [fourier_weight, Real.rpow_natCast, mul_zero] using h.const_mul K

theorem trace_squeeze (σ : ℂ) (q K E : ℝ) (j : ℕ)
    (hσ : -q < σ.im) (hE : 0 ≤ E)
    (h : ∀ᶠ T in atTop, E ≤ tailBound σ q K j T) :
    E = 0 := by
  exact le_antisymm (ge_of_tendsto (polynomial_limit σ q K j (by linarith)) h) hE

/- D stands for ∂t + i σ. No regularity or explicit polynomial representation
   is needed for this reduction on an invariant space of smooth fields. -/
theorem generalized_reduction {X : Type*} [Zero X] (D P : X → X)
    (hcomm : ∀ v, P (D v) = D (P v)) (hD : D 0 = 0)
    (ordinary : ∀ v, P v = 0 → D v = 0 → v = 0)
    (k : ℕ) (u : X) (hP : P u = 0) (hk : D^[k] u = 0) :
    u = 0 := by
  induction k generalizing u with
  | zero => exact hk
  | succ k ih =>
    apply ordinary u hP
    apply ih (D u)
    · rw [hcomm, hP, hD]
    · exact hk

/- E may be any nonnegative observation detecting an ordinary mode.
   The bound is assumed only on ordinary homogeneous states. -/
def slabHyp {X : Type*} [Zero X] (σ : ℂ) (q : ℝ) (D P : X → X) (E : X → ℝ) :=
  ∀ v, P v = 0 → D v = 0 →
    0 ≤ E v ∧ (E v = 0 → v = 0) ∧
    ∃ (K : ℝ) (j : ℕ), ∀ᶠ T in atTop, E v ≤ tailBound σ q K j T

theorem diagonal_exclusion {X : Type*} [Zero X] (σ : ℂ) (q : ℝ) (D P : X → X) (E : X → ℝ)
    (hσ : -q < σ.im)
    (hcomm : ∀ v, P (D v) = D (P v)) (hD : D 0 = 0)
    (obs : slabHyp σ q D P E)
    (k : ℕ) (u : X) (hP : P u = 0) (hk : D^[k] u = 0) :
    u = 0 := by
  apply generalized_reduction D P hcomm hD _ k u hP hk
  intro v hv hd
  obtain ⟨he, hdet, K, j, hT⟩ := obs v hv hd
  exact hdet (trace_squeeze σ q K (E v) j hσ he hT)

/- The off-diagonal map acts on the entire scalar section, so arbitrary
   derivatives of it are allowed. Its sign is fixed by row_one. -/
theorem triangular_exclusion {C S : Type*} [AddCommGroup C] [Zero S]
    (σ : ℂ) (q : ℝ) (Dc Pc : C → C) (Ds Ps : S → S) (B : S → C)
    (Ec : C → ℝ) (Es : S → ℝ) (hσ : -q < σ.im)
    (cc : ∀ v, Pc (Dc v) = Dc (Pc v)) (cs : ∀ v, Ps (Ds v) = Ds (Ps v))
    (zc : Dc 0 = 0) (zs : Ds 0 = 0) (hb : B 0 = 0)
    (oc : slabHyp σ q Dc Pc Ec) (os : slabHyp σ q Ds Ps Es)
    (k : ℕ) (c : C) (ell : S) (hc : Pc c + B ell = 0) (hs : Ps ell = 0)
    (kc : Dc^[k] c = 0) (ks : Ds^[k] ell = 0) :
    c = 0 ∧ ell = 0 := by
  have h := diagonal_exclusion σ q Ds Ps Es hσ cs zs os k ell hs ks
  rw [h, hb, add_zero] at hc
  exact ⟨diagonal_exclusion σ q Dc Pc Ec hσ cc zc oc k c hc kc, h⟩

end Stability
