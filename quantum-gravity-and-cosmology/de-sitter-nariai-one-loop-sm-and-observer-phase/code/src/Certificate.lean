import Mathlib
/- Algebraic certificates for the probe, the gauge exception, and local one-loop powers. -/
noncomputable section
namespace Nariai
open Complex
set_option maxHeartbeats 800000
section Length
variable {E : Type*} [AddCommGroup E] [Module ℝ E]
variable (H : LinearMap.BilinForm ℝ E) (b : E →ₗ[ℝ] ℝ) (u : E)
variable (sym : ∀ x y, H x y = H y x) (rep : ∀ x, H u x = b x)
def fixed (x : E) := x - (b x / b u) • u
theorem constraint (hw : b u ≠ 0) (x : E) : b (fixed b u x) = 0 := by
  simp [fixed,hw]
theorem reconstruct (x : E) : fixed b u x + (b x / b u) • u = x := sub_add_cancel _ _
theorem retract (x : E) (hx : b x = 0) : fixed b u x = x := by simp [fixed,hx]
theorem idempotent (hw : b u ≠ 0) (x : E) :
    fixed b u (fixed b u x) = fixed b u x :=
  retract b u _ (constraint b u hw x)
include rep in
theorem normal (hw : b u ≠ 0) (x : E) : H u (fixed b u x) = 0 := by
  rw [rep, constraint b u hw]
include sym rep in
theorem splitForm (hw : b u ≠ 0) (x y : E) :
    H x y = H (fixed b u x) (fixed b u y) + b x * b y / b u := by
  have hx : H x u = b x := (sym _ _).trans (rep _)
  simp only [fixed, map_sub, map_smul, LinearMap.sub_apply, LinearMap.smul_apply,
    smul_eq_mul, hx, rep]
  field_simp
  ring
include sym rep in
theorem splitSquare (hw : b u ≠ 0) (x : E) :
    H x x = H (fixed b u x) (fixed b u x) + (b x)^2 / b u := by
  simpa only [pow_two] using splitForm H b u sym rep hw x x
theorem uniqueParts (hw : b u ≠ 0) (x k : E) (a : ℝ)
    (hk : b k = 0) (hx : x = k + a • u) : a = b x / b u ∧ k = fixed b u x := by
  have eq : b x / b u = a := by rw [hx]; simp [hk, hw]
  rw [fixed,eq,hx,add_sub_cancel_right]
  exact ⟨rfl,rfl⟩
include rep in
theorem nullRadical (hw : b u = 0) : b u = 0 ∧ ∀ x, b x = 0 → H u x = 0 :=
  ⟨hw,fun x hx => (rep x).trans hx⟩
include sym rep in
theorem nullPartner (hw : b u = 0) (v : E) (hv : b v = 1) :
    ∃ w, b w = 1 ∧ H w w = 0 ∧ H u w = 1 := by
  refine ⟨v - (H v v / 2) • u, ?_, ?_, ?_⟩
  · simp [hv,hw]
  · have h : H v u = 1 := (sym _ _).trans ((rep _).trans hv)
    simp only [map_sub, map_smul, LinearMap.sub_apply, LinearMap.smul_apply,
      smul_eq_mul,h,rep,hv,hw]
    ring
  · rw [rep]; simp [hv,hw]
include sym rep in
theorem nullPlane (hw : b u = 0) (v : E) (hv : b v = 1) (a t : ℝ) :
    H (a • u + t • v) (a • u + t • v) = 2*a*t + t^2*H v v := by
  have h : H v u = 1 := (sym _ _).trans ((rep _).trans hv)
  simp only [map_add, map_smul, LinearMap.add_apply, LinearMap.smul_apply,
    smul_eq_mul,h,rep,hv,hw]
  ring
end Length
theorem positiveCost (w x : ℝ) (hw : 0 < w) (hx : x ≠ 0) : 0 < x^2/w := by positivity
theorem negativeCost (w x : ℝ) (hw : w < 0) (hx : x ≠ 0) : x^2/w < 0 :=
  div_neg_of_pos_of_neg (sq_pos_of_ne_zero hx) hw
theorem energySquare (w x y : ℝ) (hw : w ≠ 0) :
    2*x*y-w*y^2 = x^2/w - w*(y-x/w)^2 := by field_simp; ring
theorem energyBlock (w : ℝ) : 0*(-w)-1*1 = -1 := by ring
-- A choice of orientation for each negative real Gaussian and a fixed Fourier normalization.
def bare (w : ℝ) (K : ℂ) := if w < 0 then -I*K else K
def energyPhase (w : ℝ) (K : ℂ) := if w < 0 then K else I*K
theorem countByConstraint (w : ℝ) (K : ℂ) :
    energyPhase w K = I * bare w K := by
  unfold bare energyPhase
  split_ifs <;> simp [← mul_assoc]
theorem blockBare (K : ℂ) : I * ((-I)*K) = K := by simp [← mul_assoc]
theorem normalizedUp : I/(2*(Real.pi:ℂ)*I) = 1/(2*(Real.pi:ℂ)) := by
  have hp : (Real.pi:ℂ) ≠ 0 := by exact_mod_cast Real.pi_ne_zero
  field_simp
theorem normalizedDown : -I/(2*(Real.pi:ℂ)*I) = -1/(2*(Real.pi:ℂ)) := by
  rw [neg_div, normalizedUp, neg_div]
theorem downToCount : I*(-I) = 1 := by simp
def sphere (D : ℕ) := I^(D+2) * (-I)^(D-1)
def productPhase := I * (-I) * (-I)
theorem spherePhase (D : ℕ) (h : 4 ≤ D) : sphere D = -I := by
  have e : D+2 = 3+(D-1) := by omega
  unfold sphere
  rw [e,pow_add,mul_assoc,← mul_pow]
  simp [I_pow_three]
theorem exchangePhase : productPhase = -I := by simp [productPhase]
theorem countSphere (D : ℕ) (h : 4 ≤ D) : I*sphere D = 1 := by rw [spherePhase D h]; simp
theorem countProduct : I*productPhase = 1 := by rw [exchangePhase]; simp
theorem relative (D : ℕ) (h : 4 ≤ D) (c : ℂ) (hc : c ≠ 0) :
    c*productPhase / (c*sphere D) = 1 := by
  rw [exchangePhase,spherePhase D h]
  exact div_self (mul_ne_zero hc (neg_ne_zero.mpr I_ne_zero))
theorem mixed (D : ℕ) (h : 4 ≤ D) : productPhase/(I*sphere D) = -I := by
  rw [countSphere D h, exchangePhase, div_one]
theorem turns (D : ℕ) (h : 4 ≤ D) :
    D+2+(D-1) = 2*D+1 ∧ Odd (D+2+(D-1)) ∧ Odd (1+1+1:ℕ) := by
  exact ⟨by omega,⟨D,by omega⟩,⟨1,rfl⟩⟩
theorem turnsFour : (4+2+(4-1):ℕ) = 9 ∧ (1+1+1:ℕ) = 3 := by decide
theorem parityOnly (a b : ℤ) (ha : Odd a) (hb : Odd b) :
    I^a/I^b = 1 ∨ I^a/I^b = -1 := by
  obtain ⟨r, hr⟩ := ha
  obtain ⟨s, hs⟩ := hb
  rw [← zpow_sub₀ I_ne_zero,hr,hs,show 2*r+1-(2*s+1)=2*(r-s) by ring,zpow_mul,
      show I^(2:ℤ) = -1 by norm_num]
  rcases Int.even_or_odd (r-s) with h | h
  · exact Or.inl h.neg_one_zpow
  · exact Or.inr h.neg_one_zpow
theorem emptySphere : I^6 = -1 := by
  rw [show (6:ℕ) = 2*3 by decide,pow_mul,I_sq]; norm_num
theorem emptyFour : I*(-I)/I^6 = -1 := by rw [emptySphere]; simp
theorem changeSign : (-I)^4 = 1 := by
  rw [show (4:ℕ)=2*2 by decide,pow_mul,neg_sq,I_sq]; norm_num
theorem scalarQuartet (n : ℕ) : (-I)^(4*n) = 1 := by rw [pow_mul,changeSign,one_pow]
theorem jacobi (k : ℤ) : k^2-1 < 0 ↔ k = 0 := by
  constructor
  · intro h
    have e : -1 < k := by nlinarith
    have f : k < 1 := by nlinarith
    omega
  · rintro rfl; norm_num
theorem jacobiKernel (k : ℤ) : k^2-1 = 0 ↔ k = -1 ∨ k = 1 := by
  rw [show k^2-1=(k+1)*(k-1) by ring,mul_eq_zero]; omega
theorem flatKernel (k : ℤ) : 0 ≤ k^2 ∧ (k^2 = 0 ↔ k = 0) :=
  ⟨sq_nonneg _,by simp⟩
theorem brokenSphere (D : ℤ) : D*(D+1)-2-(D-1)*(D-2) = 4*(D-1) := by ring
theorem brokenProduct (D : ℤ) : 6+(D-1)*(D-2)-2-(D-2)*(D-3) = 2*D := by ring
theorem orbitPower : (4:ℚ)/2-6/2 = -1 := by norm_num
theorem lineConstant (p s : ℝ) (hp : 0 < p) (hs : 0 < s) (h : s^2 = 3) :
    (1/p)/((8*p^3/3)*(s/(2*p))^3/2) = 2/(s*p) := by
  field_simp
  nlinarith [congrArg (fun x : ℝ => s*x) h]
section Modes
def active (n l : ℕ) : ℤ := if n ≤ l then 1 else 0
def axes (l n : ℕ) : ℤ := active 1 l + active 1 n
def scal (l n : ℕ) : ℤ := if l+n=0 then 0 else 1
def iso (l n : ℕ) : ℤ := if l+n=1 then 1 else 0
def symm (l n : ℕ) : ℤ := 2+2*(active 2 l+active 2 n)+4*active 1 l*active 1 n
def trans (l n : ℕ) : ℤ := 2*axes l n - scal l n
def tt (l n : ℕ) : ℤ := symm l n - 1 - 2*axes l n + iso l n
def ev (l n : ℕ) : ℤ := (l:ℤ)*(l+1)+(n:ℤ)*(n+1)-2
theorem multiplicity (l n : ℕ) : tt l n =
    if 2 ≤ l ∧ 2 ≤ n then 5 else if (l=1 ∧ 2 ≤ n) ∨ (n=1 ∧ 2 ≤ l) then 3
    else if l+n=1 then 0 else 1 := by
  rcases l with _|_|l <;> rcases n with _|_|n <;> simp [tt,symm,axes,iso,active]
  omega
theorem net (l n : ℕ) : tt l n - (trans l n - iso l n) =
    if 2 ≤ l ∧ 2 ≤ n then 2 else if l=1 ∧ n=1 then -2 else if l+n=0 then 1 else 0 := by
  rcases l with _|_|l <;> rcases n with _|_|n <;> simp [tt,symm,axes,iso,active,trans,scal]
  split_ifs <;> omega
theorem photon (l n : ℕ) : trans l n - scal l n =
    if 0 < l ∧ 0 < n then 2 else 0 := by
  cases l <;> cases n <;> simp [trans,axes,active,scal]
theorem gap (l n : ℕ) (h : 2 ≤ l) : 4 ≤ ev l n := by
  have hh : (2:ℤ) ≤ l := by exact_mod_cast h
  unfold ev
  nlinarith [Int.natCast_nonneg n]
theorem reflectEv (l n : ℕ) : ev l n = ev n l := by unfold ev; ring
theorem low (l n : ℕ) (h : ev l n ≤ 0) : l+n ≤ 1 := by
  by_cases a : 2 ≤ l
  · have := gap l n a; omega
  by_cases b : 2 ≤ n
  · rw [reflectEv] at h; have := gap n l b; omega
  have : l ≤ 1 := by omega
  have : n ≤ 1 := by omega
  interval_cases l <;> interval_cases n <;> norm_num [ev] at *
theorem exchange (l n : ℕ) : (tt l n ≠ 0 ∧ ev l n < 0) ↔ l=0 ∧ n=0 := by
  constructor
  · rintro ⟨a,b⟩
    have := low l n b.le
    have ne : l+n ≠ 1 := by
      intro h
      rw [multiplicity] at a
      split_ifs at a <;> omega
    omega
  · rintro ⟨rfl,rfl⟩; norm_num [multiplicity,ev]
theorem noTTKernel (l n : ℕ) (h : ev l n = 0) : tt l n = 0 := by
  have e := low l n h.le
  have a : l ≤ 1 := by omega
  have b : n ≤ 1 := by omega
  interval_cases l <;> interval_cases n <;> norm_num [ev,multiplicity] at *
theorem exchangeOne : tt 0 0 = 1 ∧ ev 0 0 = -2 := by decide
theorem netLow : (tt 1 1 - trans 1 1)*9+tt 0 0 = -17 := by decide
theorem spinShift (x : ℤ) : x-4+2=x-2 ∧ x-1-1=x-2 := by omega
theorem traceGap (l n : ℕ) (h : l+n ≠ 0) : 4 < 3*(ev l n+2) := by
  have u : (1:ℤ) ≤ (l:ℤ)+n := by exact_mod_cast (show 1 ≤ l+n by omega)
  unfold ev
  nlinarith [show (0:ℤ) ≤ (l:ℤ)*((l:ℤ)-1) by
               rcases l with _|l <;> simp,
             show (0:ℤ) ≤ (n:ℤ)*((n:ℤ)-1) by
               rcases n with _|n <;> simp]
theorem sphereTT (k : ℝ) (h : 2 ≤ k) : 0 < k*(k+3) ∧ 0 < (k-1)*(k+4) := by
  constructor <;> nlinarith
theorem productScalar (q k : ℝ) (hq : 2 ≤ q) (hk : 2 ≤ k) :
    2 < k*(k+q-1)/(q-1) := by
  rw [lt_div_iff₀ (by linarith : 0 < q-1)]
  nlinarith
theorem exceptionalEigen : ev 0 1 = 0 ∧ iso 0 1 = 1 ∧ tt 0 1 = 0 := by decide
theorem traceAction (a : ℝ) : -(6*2-8)*(a/2)^2/4 = -a^2/4 := by ring
theorem gaugeObstruction (a b : ℝ) : b-(2*a+2*b)/2=0 ↔ a=0 := by constructor <;> intro <;> linarith
theorem traceHessian (g : ℝ) (hg : 0 < g) : (-1/(2*g))⁻¹ = -2*g := by field_simp
theorem traceVariance (g p : ℝ) (hp : 0 < p) :
    (-2*g)*p^2*(3/(4*p)) = -3*p*g/2 := by field_simp; ring
theorem dipoleCancel (g p : ℝ) : 3*p*g*(1/2)-3*p*g/2 = 0 := by ring
theorem finiteShift (x y p : ℝ) : (x-3*p/2-y)/2 = (x-y)/2-3*p/4 := by ring
theorem ringFraction (l b : ℝ) (hl : l ≠ 2) (hb : b ≠ -2) (he : l+b ≠ 0) :
    l/((l-2)*(l+b)) = (2/(l-2)+b/(l+b))/(b+2) := by
  have : l-2 ≠ 0 := sub_ne_zero.mpr hl
  have : b+2 ≠ 0 := fun h => hb (by linarith)
  field_simp
  ring
theorem ringLimit : (2:ℚ)*(1/3)=2/3 ∧ (1:ℚ)/2=1/2 := by norm_num
theorem ringNorm (a : ℝ) (h : 2 < a) : (a/2)^2/(a*(a-2)/2) = a/(2*(a-2)) := by
  have : 0 < a-2 := by linarith
  have : 0 < a := by linarith
  field_simp
theorem ringPositive (l n : ℕ) (h : 2 ≤ l) : 0 < ev l n := by have := gap l n h; omega
end Modes
section Shell
theorem exactAction (a b : ℝ) : (1+a)+(1+b)-(1+a)*(1+b)=1-a*b := by ring
theorem homogeneousInverse (d x y : ℝ) (h : 4*y=1) (k : 4*x+2*(d-4)*y=0) :
    x = -(d-4)/8 := by
  have eq : y=1/4 := by linarith
  rw [eq] at k
  linarith
theorem homogeneousFour (x y : ℝ) (h : 4*y=1) (k : 4*x+2*((4:ℝ)-4)*y=0) :
    x=0 := by have := homogeneousInverse 4 x y h k; linarith
theorem junction (r m M : ℝ) (hr : 0 < r)
    (a : 1-2*M/r-r^2/3=m^2/(4*r^2)) (b : 2*M/r^2-2*r/3= -m^2/(2*r^3)) :
    M=r*(1-2*r^2/3) ∧ m^2=4*r^2*(r^2-1) := by
  field_simp at a b
  have t : r*(M-r*(1-2*r^2/3))=0 := by linarith
  have j := (mul_eq_zero.mp t).resolve_left hr.ne'
  constructor
  · linarith
  · nlinarith [congrArg (fun z : ℝ => r*z) j]
theorem massEnd (u : ℝ) (l : 1 ≤ u) (h : u ≤ 3/2) : 4*u*(u-1) ≤ 3 := by nlinarith
theorem horizon (p r : ℝ) (e : p*(3-p^2)=2*r*(3-2*r^2)) :
    (1-p)^2*(2+p) = 2*(r-1)*(2*r^2+2*r-1) := by linarith
theorem scaledHorizon (p r z q : ℝ) (e : p*(3-p^2)=2*r*(3-2*r^2))
    (hr : r^2=1+z^2) (hp : p=1-z*q) (hz : z ≠ 0) :
    q^2*(3-z*q)*(r+1) = 2*(2*r^2+2*r-1) := by
  have a := horizon p r e
  rw [hp] at a
  apply mul_left_cancel₀ (pow_ne_zero 2 hz)
  linear_combination (r+1)*a + 2*(2*r^2+2*r-1)*hr
theorem lengthSquared (p r : ℝ) (e : p*(3-p^2)=2*r*(3-2*r^2))
    (hp : 0 < p) (hu : p < 1) (hr : 1 ≤ r) :
    16*p^2*(r^2-1)/(1-p^2)^2 =
      8*p^2*(2+p)*(r+1)/((1+p)^2*(2*r^2+2*r-1)) := by
  have a := horizon p r e
  have : 0 < 1-p^2 := by nlinarith
  have : 0 < 2*r^2+2*r-1 := by nlinarith
  rw [div_eq_div_iff (by positivity) (by positivity)]
  linear_combination -8*p^2*(r+1)*(1+p)^2*a
theorem pFactor (p : ℝ) (h : 0 < p) : 0 < 2/p+1/(2+p)-2/(1+p) := by
  have : 2/(1+p) < 2/p := by apply div_lt_div_of_pos_left <;> linarith
  linarith [show 0 < 1/(2+p) by positivity]
theorem rFactor (r : ℝ) (h : 1 ≤ r) : 2*r^2+2*r-1 < (r+1)*(4*r+2) := by nlinarith
theorem centerRoot (q : ℝ) (hq : 0 < q) (e : q^2*3*2=6) : q=1 := by nlinarith
theorem centerJacobian : (2:ℝ)*1*3*2=12 ∧ (12:ℝ) ≠ 0 := by norm_num
-- The smooth branch exists by the nonzero implicit Jacobian. Differentiate the
-- polynomial system on that branch, including the removable singularity.
open Filter
theorem shellDerivative (q r : ℝ → ℝ) (a b : ℝ)
    (hq : q 0=1) (hr : r 0=1) (dq : HasDerivAt q a 0) (dr : HasDerivAt r b 0)
    (u : ∀ᶠ z in nhds (0:ℝ), r z ^ 2 = 1 + z^2)
    (v : ∀ᶠ z in nhds (0:ℝ), q z ^ 2*(3-z*q z)*(r z+1)=2*(2*r z ^ 2+2*r z-1)) :
    b=0 ∧ a=1/6 := by
  have id0 := hasDerivAt_id' (0:ℝ)
  have f := (dr.pow 2).unique (((id0.pow 2).const_add 1).congr_of_eventuallyEq u)
  have g := (((dq.pow 2).mul ((id0.mul dq).const_sub 3)).mul (dr.add_const 1)).unique
    ((((((dr.pow 2).const_mul 2).add (dr.const_mul 2)).sub_const 1).const_mul 2).congr_of_eventuallyEq v)
  norm_num [hr,hq] at f g
  constructor <;> linarith
theorem lengthDerivative (q : ℝ → ℝ) (hq : q 0=1) (dq : HasDerivAt q (1/6) 0) :
    HasDerivAt (fun z => 4*Real.pi*(1-z*q z)/(q z*(2-z*q z))) (-4*Real.pi/3) 0 := by
  have d := (hasDerivAt_id' (0:ℝ)).mul dq
  have a := ((d.const_sub 1).const_mul (4*Real.pi)).div (dq.mul (d.const_sub 2)) (by simp [hq])
  convert a using 1
  norm_num [hq]
  ring
theorem shellMassDerivative (r : ℝ → ℝ) (hr : r 0=1) (dr : HasDerivAt r 0 0) :
    HasDerivAt (fun z => 2*r z*z) 2 0 := by
  convert (dr.const_mul 2).mul (hasDerivAt_id' (0:ℝ)) using 1
  norm_num [hr]
theorem variance (G : ℝ) : -G*(-4*Real.pi/3)/2 = 2*Real.pi*G/3 := by ring
theorem realAxis (G : ℝ) (h : 0 < G) : 0 < 2*Real.pi*G/3 := by positivity
theorem cosmological (r : ℝ) (h : 1 < 3*r^2) : 8*(1+3*r^2)/(1-3*r^2)^3 < 0 := by
  apply div_neg_of_pos_of_neg (by positivity)
  exact Odd.pow_neg (by decide) (by linarith)
theorem sphereFinite : (8:ℚ)*(1+3)/(1-3)^3 = -4 := by norm_num
end Shell
section Local
def ag (x v : ℚ) := (106*x-783*v)/45
def av (x v : ℚ) := (-13*x-36*v)/90
def af (x v : ℚ) := (7*x-36*v)/360
def ah (x v : ℚ) := (x-3*v)/90
def delta (a : ℚ → ℚ → ℚ) := a 4 (2/3)-a 2 1
def power (v f h : ℚ) := 2+(delta ag+v*delta av+f*delta af+h*delta ah)/2
theorem gravLog : delta ag = 473/45 := by norm_num [delta,ag]
theorem maxLog : delta av = -7/45 := by norm_num [delta,av]
theorem fermLog : delta af = 13/180 := by norm_num [delta,af]
theorem higgsLog : delta ah = 1/30 := by norm_num [delta,ah]
theorem pGravity : power 0 0 0 = 653/90 := by norm_num [power,gravLog]
theorem pPhoton : power 1 0 0 = 323/45 := by norm_num [power,gravLog,maxLog]
theorem pOne : power 1 1 0 = 2597/360 := by norm_num [power,gravLog,maxLog,fermLog]
theorem pThree : power 1 3 0 = 2623/360 := by norm_num [power,gravLog,maxLog,fermLog]
theorem pSM : power 12 45 4 = 577/72 := by norm_num [power,gravLog,maxLog,fermLog,higgsLog]
theorem enhancement : power 12 45 4-power 0 0 0 = 91/120 := by rw [pSM,pGravity]; norm_num
theorem withProbe : power 1 0 0-1/2 = 601/90 := by rw [pPhoton]; norm_num
theorem absoluteG : ag 2 1/2-5= -1021/90 ∧ ag 4 (2/3)/2-3= -184/45 ∧
    ag 3 (3/4)/2-4= -839/120 := by norm_num [ag]
theorem zGrav : ag 4 (2/3)+12-1=397/45 ∧ ag 2 1+20+5-1=509/45 ∧ ag 3 (3/4)+16-1=541/60 := by
  norm_num [ag]
theorem zPhoton : av 4 (2/3)+2=52/45 ∧ av 2 1+2=59/45 ∧ av 3 (3/4)+2=19/15 := by norm_num [av]
theorem zDirac : -2*af 4 (2/3)= -1/45 ∧ -2*af 2 1=11/90 := by norm_num [af]
theorem zScalar : ah 4 (2/3)=1/45 ∧ ah 2 1= -1/90 ∧ ah 3 (3/4)=1/120 := by norm_num [ah]
def inv (c n s : ℚ) := 16*c-9*n-6*s
theorem euler : inv 3 4 2 = 0 := by norm_num [inv]
theorem volume : inv (3/4) (2/3) 1 = 0 := by norm_num [inv]
theorem linearLocal (a b : ℚ) :
    inv (3*a+3*b/4) (4*a+2*b/3) (2*a+b)=0 := by unfold inv; ring
theorem invariantUnique (a b c : ℚ) (x : 3*a+4*b+2*c=0) (v : 3*a/4+2*b/3+c=0) :
    b= -9*a/16 ∧ c= -6*a/16 := by constructor <;> linarith
theorem logEntropy : inv (-4) (-3) (-5)= -7 := by norm_num [inv]
theorem electric : inv 1 1 1=1 := by norm_num [inv]
theorem anomalyCancel : inv (ag 3 (3/4)+av 3 (3/4)) (ag 4 (2/3)+av 4 (2/3))
    (ag 2 1+av 2 1)=0 := by norm_num [inv,ag,av]
theorem noSphere (s n q : ℚ) (x : 2*s+4*n+2*q=0) (v : s+2*n/3+q/3=0) :
    s=0 ∧ q= -2*n := by constructor <;> linarith
theorem orbifold : (1:ℚ)/4=2/8 := by norm_num
theorem gravCP (u : ℚ) : 2*u*(u^2-9)=2*u^3-18*u := by ring
theorem vectorCP (u : ℚ) : 2*u*(u^2-9/4)=2*u^3-9*u/2 := by ring
theorem anomalyCubic : (1:ℚ)/4-(1+1/2+1/3)/2= -2/3 := by norm_num
theorem anomalyLinear : (0:ℚ)-(1:ℚ)= -1 := by norm_num
end Local
end Nariai
namespace Nariai
open Filter Topology
section Plane
variable {V : Type*} [AddCommGroup V] [Module ℝ V]
variable (H : LinearMap.BilinForm ℝ V) (b : V →ₗ[ℝ] ℝ) (u v : V)
variable (hs : ∀ x y, H x y = H y x) (hu : ∀ x, H u x = b x)
variable (hv : b v = 1) (hz : H v v = 0)
def residual (x : V) := x - (b x - b u * H v x) • v - H v x • u
include hv in
theorem residualLength (x : V) : b (residual H b u v x) = 0 := by
  simp only [residual,map_sub,map_smul,smul_eq_mul,hv]
  ring
include hv hs hu hz in
theorem residualOrthogonal (x : V) : H v (residual H b u v x) = 0 := by
  have he : H v u = 1 := (hs _ _).trans ((hu _).trans hv)
  simp [residual,hz,he]
include hv hs hu hz in
theorem fullPlane (x : V) :
    H x x = H (residual H b u v x) (residual H b u v x) +
      2*b x*H v x - b u*(H v x)^2 := by
  have he : H v u = 1 := (hs _ _).trans ((hu _).trans hv)
  have ex : H x u = b x := (hs _ _).trans (hu _)
  have vx : H x v = H v x := hs _ _
  simp only [residual,map_sub,map_smul,LinearMap.sub_apply,LinearMap.smul_apply,
    smul_eq_mul,hz,he,ex,vx,hu,hv]
  ring
include hv hs hu hz in
theorem planeSurjects (a t : ℝ) :
    ∃ x, b x = a ∧ H v x = t := by
  have he : H v u = 1 := (hs _ _).trans ((hu _).trans hv)
  refine ⟨(a-b u*t) • v + t • u, ?_, ?_⟩
  · simp [hv]; ring
  · simp [he,hz]
end Plane

-- k=n+1, q n=P_{2k}(0)^2. Exact telescopers for both exceptional ring sums.
def q : ℕ → ℝ
  | 0 => 1/4
  | n+1 => q n * ((2*(n:ℝ)+3)/(2*n+4))^2
def a0 (x : ℝ) := 2*(6*x^2-3*x+1)/(3*(2*x-1)^2)
def a1 (x : ℝ) := 2*x/(2*x-1)
def term (b x : ℝ) :=
  (4*x+1)*(2*x*(2*x+1))/((2*x*(2*x+1)-2)*(2*x*(2*x+1)+b-2))
theorem qstrong (n : ℕ) : 0 ≤ q n ∧ q n ≤ 1/((n:ℝ)+2) := by
  induction n with
  | zero => norm_num [q]
  | succ n ih =>
    rw [q]
    push_cast
    refine ⟨mul_nonneg ih.1 (sq_nonneg _), le_trans (mul_le_mul_of_nonneg_right ih.2 (sq_nonneg _)) ?_⟩
    field_simp
    nlinarith [Nat.cast_nonneg (α := ℝ) n]
theorem qbounds (n : ℕ) : 0 ≤ q n ∧ q n ≤ 1/((n:ℝ)+1) := by
  refine ⟨(qstrong n).1, (qstrong n).2.trans ?_⟩
  apply one_div_le_one_div_of_le (by positivity)
  linarith
theorem step0 (x : ℝ) (h : 1 ≤ x) :
    term 0 x = a0 x - ((2*x+1)/(2*x+2))^2*a0 (x+1) := by
  unfold term a0
  have : 0 < 2*x-1 := by linarith
  have : 0 < 2*(x+1)-1 := by linarith
  have : 0 < 2*x*(2*x+1)-2 := by nlinarith
  simp only [add_zero]
  rw [show 2*x*(2*x+1)-2 = (2*x-1)*(2*x+2) by ring,
    show 2*(x+1)-1=2*x+1 by ring]
  have hx : 0 < x*2-1 := by linarith
  field_simp [hx]
  ring
theorem step1 (x : ℝ) (h : 1 ≤ x) :
    term 2 x = a1 x - ((2*x+1)/(2*x+2))^2*a1 (x+1) := by
  unfold term a1
  have : 0 < 2*x-1 := by linarith
  have : 0 < 2*(x+1)-1 := by linarith
  have : 0 < 2*x*(2*x+1)-2 := by nlinarith
  rw [add_sub_cancel_right,show 2*x*(2*x+1)-2 = (2*x-1)*(2*x+2) by ring,
    show 2*(x+1)-1=2*x+1 by ring]
  have hx : 0 < x*2-1 := by linarith
  field_simp [hx]
  ring
theorem bound0 (x : ℝ) (h : 1 ≤ x) : 0 ≤ a0 x ∧ a0 x ≤ 3 := by
  unfold a0
  have : 0 < 2*x-1 := by linarith
  constructor
  · exact div_nonneg (by nlinarith) (by positivity)
  · rw [div_le_iff₀ (by positivity)]
    nlinarith
theorem bound1 (x : ℝ) (h : 1 ≤ x) : 0 ≤ a1 x ∧ a1 x ≤ 3 := by
  unfold a1
  have : 0 < 2*x-1 := by linarith
  constructor
  · positivity
  · rw [div_le_iff₀ (by positivity)]
    linarith
def ringSeries (b : ℝ) (n : ℕ) := q n * term b ((n:ℝ)+1)
theorem ringSum (b : ℝ) (hb : 0 ≤ b) (A : ℝ → ℝ)
    (hstep : ∀ x : ℝ, 1 ≤ x → term b x = A x - ((2*x+1)/(2*x+2))^2*A (x+1))
    (hA : ∀ x : ℝ, 1 ≤ x → 0 ≤ A x ∧ A x ≤ 3) :
    HasSum (ringSeries b) (q 0*A 1) := by
  let f (n : ℕ) := q n * A ((n:ℝ)+1)
  have h (n : ℕ) : 1 ≤ (n:ℝ)+1 := by simp
  have nn (n : ℕ) : 0 ≤ ringSeries b n := by
    have d : 0 < 2*((n:ℝ)+1)*(2*(n+1)+1)-2 := by nlinarith [(h n)]
    have d' : 0 < 2*((n:ℝ)+1)*(2*(n+1)+1)+b-2 := by linarith
    unfold ringSeries term
    exact mul_nonneg (qbounds n).1 (by positivity)
  have step (n : ℕ) : ringSeries b n = f n - f (n+1) := by
    unfold ringSeries f
    rw [hstep _ (h n),q]
    push_cast
    ring
  have lim : Tendsto f atTop (𝓝 0) := by
    have hh := (tendsto_one_div_add_atTop_nhds_zero_nat (𝕜 := ℝ)).mul_const 3
    rw [zero_mul] at hh
    apply squeeze_zero _ _ hh
    · exact fun n => mul_nonneg (qbounds n).1 (hA _ (h n)).1
    · exact fun n => mul_le_mul (qbounds n).2 (hA _ (h n)).2 (hA _ (h n)).1 (by positivity)
  apply (hasSum_iff_tendsto_nat_of_nonneg nn _).mpr
  simp_rw [step, Finset.sum_range_sub']
  simpa [f] using (tendsto_const_nhds (x := f 0)).sub lim
theorem smearAll : HasSum (ringSeries 0) (2/3) := by
  convert ringSum 0 le_rfl a0 step0 bound0 using 1
  norm_num [q,a0]
theorem dipoleAll : HasSum (ringSeries 2) (1/2) := by
  convert ringSum 2 (by norm_num) a1 step1 bound1 using 1
  norm_num [q,a1]
theorem shellAgrees (G : ℝ) :
    Real.pi*G*(∑' n, ringSeries 0 n) = -G*(-4*Real.pi/3)/2 := by
  rw [smearAll.tsum_eq]
  ring
theorem dipoleAllZero (G : ℝ) :
    3*Real.pi*G*(∑' n, ringSeries 2 n)-3*Real.pi*G/2 = 0 := by
  rw [dipoleAll.tsum_eq]
  ring
end Nariai
