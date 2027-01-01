import CoreProof
open Polynomial Matrix
namespace Audit
set_option maxHeartbeats 1300000

/- Algebra extracted from the factorization and null-line arguments. -/
theorem rank_two_radical (a b c : ℝ)
    (trace0 : 2*b = 0) (det0 : b*b-a*c = 0) :
    b = 0 ∧ (a = 0 ∨ c = 0) := by
  have h : b = 0 := by linarith
  refine ⟨h, mul_eq_zero.mp ?_⟩
  rw [h] at det0
  linarith

theorem unique_null_line (a c : ℝ) (hc : c ≠ 0) (h : a^2*c = 0) :
    a = 0 := by
  exact (pow_eq_zero_iff (by decide : 2 ≠ 0)).mp ((mul_eq_zero.mp h).resolve_right hc)

theorem split_binary (u v b c : ℝ) :
    2*b*u*v+c*v^2 = v*(2*b*u+c*v) := by ring

theorem gauge_both (a b : ℝ) (h : ∀ x y : ℝ, a*y+x*b = 0) : a = 0 ∧ b = 0 := by
  constructor
  · simpa using h 0 1
  · simpa using h 1 0

theorem gauge_linear (a b c : ℝ) (h : a+b = 0) (i : b+c = 0) (j : c+a = 0) :
    a = 0 ∧ b = 0 ∧ c = 0 := by constructor <;> [linarith; constructor <;> linarith]

theorem momentum_budget (a b c : ℕ) (h : a+b+c = 4) (ha : 2 ≤ a) (hb : 2 ≤ b) :
    a = 2 ∧ b = 2 ∧ c = 0 := by omega

theorem boost_cancel (x y z : ℝ) (hp : x + 2*y + z = 0) (hm : x - 2*y + z = 0) :
    y = 0 ∧ z = -x := by constructor <;> linarith

theorem sectional_constant (x y z : ℝ) (h₁ : x+z = 0) (h₂ : y+z = 0) : x=y := by linarith

theorem screen_norm (n s u a w : ℝ) (hn : n ≠ 0) :
    s+2*w-a^2-2*a*(u+a)+(n+1)*a^2-((u+a)-(n+1)*a)^2/n =
    s-u^2/n+2*(w-a^2) := by field_simp; ring

theorem trace_solve (n s u : ℝ) (hn : n ≠ 0)
    (h : 2*s = (n+2)*(s-u^2/n)) : s = (n+2)*(u/n)^2 := by
  field_simp at h ⊢
  nlinarith

theorem square_solve (n s u : ℝ) (hn : n ≠ 0) (h : s = (n+2)*(u/n)^2) :
    (s-u^2/n)/2 = (u/n)^2 := by rw [h]; field_simp; ring

theorem reflection_index (d p q : ℤ) (h : p+q=d) (e : p-q=d-2) :
    p=d-1 ∧ q=1 := by omega

theorem rank_one_null {ι : Type} [Fintype ι] [DecidableEq ι] (v w : ι → ℚ) :
    (vecMulVec v w).trace = w ⬝ᵥ v := by rw [trace_vecMulVec,dotProduct_comm]

theorem scalar_reflection {ι : Type} [Fintype ι] [DecidableEq ι]
    (v w : ι → ℚ) (a : ℚ) (ha : w ⬝ᵥ v = a) :
    (a • (1 : Matrix ι ι ℚ) - (2:ℚ) • vecMulVec v w)^2 = a^2 • 1 := by
  have r : vecMulVec v w * vecMulVec v w = a • vecMulVec v w := by
    rw [vecMulVec_mul_vecMulVec,ha]
    ext i j
    simp [vecMulVec_apply]
    ring
  simp only [sq, sub_mul, mul_sub, Matrix.smul_mul, Matrix.mul_smul, one_mul, mul_one, r]
  ext i j
  simp only [Matrix.sub_apply, Matrix.smul_apply, smul_eq_mul]
  ring

theorem antiequivariance {ι : Type} (f : ι → ℝ) (h : f = -f) : f = 0 := by
  ext i
  have e := congrFun h i
  simp only [Pi.neg_apply] at e
  exact show f i = 0 by linarith

theorem central_obstruction {W V : Type} [AddCommGroup V] [Module ℝ V]
    (op : W → W) (f : W → V) (fixed : ∀ x, op x = x) (cov : ∀ x, f (op x) = -f x) :
    ∀ x, f x = 0 := by
  intro x
  have h := cov x
  rw [fixed] at h
  have g : (2:ℝ) • f x = 0 := by rw [two_smul, ← eq_neg_iff_add_eq_zero]; exact h
  exact (smul_eq_zero.mp g).resolve_left (by norm_num)

theorem d5_minimal (a b c m : ℕ) (hv : a ≥ 2) (hp : b ≥ 2)
    (h : m = 2+2*a+b+c) : m ≥ 8 := by omega

theorem exception_order (a b : ℕ) (ha : a=2) (hb : b=1) :
    2*(2*a+b)=10 := by omega

theorem scalar_partner (s x : ℝ) (hx : x ≠ 0) (h : s*x=0) :
    s=0 := (mul_eq_zero.mp h).resolve_right hx

theorem zero_order_escape (f q c : ℝ) (h : f+c*q*f=0) (hc : 1+c*q ≠ 0) : f=0 := by
  apply (mul_eq_zero.mp (show (1+c*q)*f=0 by linarith)).resolve_left hc

theorem null_pair_polarize (p b q : ℝ) (hp : p=0) (hq : q=0) (h : p+2*b+q=0) :
    b=0 := by linarith

/- The Ricci change of variables, including its second derivative. -/
theorem change_of_splitting (a b c s t u x y : ℝ) :
    a*x^2+2*b*x*y+c*y^2-s*t*x^2 =
    (a+2*b*u+c*u^2-s*t)*x^2 + 2*(b+c*u)*x*(y-u*x) + c*(y-u*x)^2 := by ring

theorem suppress_mixed (p q r s : ℝ) (hq : q=0) (hr : r=0) :
    p+2*q*s+r*s^2=p := by rw [hq,hr]; ring

theorem ricci_leg (a b c x y : ℝ) (h : a=0) (k : x=0) :
    a+2*b*y+c*x*y=2*b*y := by rw [h,k]; ring

theorem ricci_transport (a b c u t s : ℝ) (h : a+2*b*u+c*u^2+s*t=0)
    (h₁ : b+c*u=0) (h₂ : c=0) (h₃ : s=0) : a=0 := by
  rw [h₂] at h₁
  rw [h₂,h₃] at h
  simp at h₁
  rw [h₁] at h
  simpa using h

theorem trace_reversal (D t : ℝ) : t-D*t/2 = -(D-2)*t/2 := by ring

theorem trace_inverse (D t : ℝ) (hd : D ≠ 2) : -2*(t-D*t/2)/(D-2)=t := by
  have h : D-2 ≠ 0 := sub_ne_zero.mpr hd
  field_simp
  ring

theorem three_planes {V : Type} [AddCommGroup V] [Module ℝ V] (f : V →ₗ[ℝ] ℝ)
    (A B C : Submodule ℝ V) (span : A ⊔ B ⊔ C = ⊤)
    (a : A ≤ LinearMap.ker f) (b : B ≤ LinearMap.ker f) (c : C ≤ LinearMap.ker f) :
    f=0 := by
  have h : A ⊔ B ⊔ C ≤ LinearMap.ker f := sup_le (sup_le a b) c
  rw [span] at h
  exact LinearMap.ker_eq_top.mp (top_unique h)

theorem rank_pair {V : Type} [AddCommGroup V] [Module ℝ V]
    (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ) (s : ∀ x y, B x y=B y x) (x y : V)
    (a : B x x=0) (b : B y y=0) (c : B (x+y) (x+y)=0) : B x y=0 := by
  simp only [map_add,LinearMap.add_apply,a,b,s y x] at c
  linarith

theorem kill_spanning {V : Type} [AddCommGroup V] [Module ℝ V]
    (S : Set V) (sp : Submodule.span ℝ S = ⊤) (B : V →ₗ[ℝ] V →ₗ[ℝ] ℝ)
    (h : ∀ x ∈ S, ∀ y ∈ S, B x y=0) : B=0 := by
  have hz : ∀ x ∈ S, B x=0 := by
    intro x hx
    apply LinearMap.ker_eq_top.mp
    apply top_unique
    rw [← sp, Submodule.span_le]
    exact fun y hy => h x hx y hy
  apply LinearMap.ker_eq_top.mp
  apply top_unique
  rw [← sp, Submodule.span_le]
  exact fun x hx => hz x hx

theorem cubic_ideal (x u v w : ℝ) : (x*u)*(x*v)*(x*w) = x^3*(u*v*w) := by ring

theorem cubic_residual (x u v w : ℝ) :
    (x+u)*(x+v)*(x+w) - x^3 = x^2*(u+v+w)+x*(u*v+v*w+w*u)+u*v*w := by ring

theorem mixed_hessian (x y z a b c d e f : ℝ) :
    (x+a+d)*(y+b+e)*(z+c+f) - (x+a)*(y+b)*(z+c) - (x+d)*(y+e)*(z+f) + x*y*z =
    x*(b*f+c*e)+y*(a*f+c*d)+z*(a*e+b*d) + (a+d)*(b+e)*(c+f)-a*b*c-d*e*f := by ring

theorem lower_shell_cost (i j m : ℕ) (h : i+j=m) (hj : 1 ≤ j) :
    m < i+2*j := by omega

theorem tangent_solve (a b c d x y : ℂ) (h : a*d-b*c ≠ 0)
    (p : a*x+b*y=0) (q : c*x+d*y=0) : x=0 ∧ y=0 := by
  have u : (a*d-b*c)*x=0 := by linear_combination d*p-b*q
  have v : (a*d-b*c)*y=0 := by linear_combination a*q-c*p
  exact ⟨(mul_eq_zero.mp u).resolve_left h, (mul_eq_zero.mp v).resolve_left h⟩

theorem incidence_curve (p : ℂ[X]) (a b c : ℂ) (hp : p.natDegree ≤ 4)
    (h : ((X-C a)*(X-C b)*(X-C c))^2 ∣ p) : p=0 := by
  apply eq_zero_of_dvd_of_natDegree_lt h
  have ha := X_sub_C_ne_zero a
  have hb := X_sub_C_ne_zero b
  have hc := X_sub_C_ne_zero c
  rw [natDegree_pow,natDegree_mul (mul_ne_zero ha hb) hc,natDegree_mul ha hb]
  simp
  omega

theorem bracket_budget (m : ℕ) (h : 2*(m-1) ≤ 4) : m ≤ 3 := by omega
theorem alternating_quotient (z : ℂ) (h : z = -z) : z=0 := by
  apply (mul_eq_zero.mp (show 2*z=0 by rw [two_mul, ← eq_neg_iff_add_eq_zero]; exact h)).resolve_left
  norm_num

theorem spectator_det : (1:ℂ)*2-1*1 ≠ 0 := by norm_num

theorem gradient_window (m a : ℝ) (h : a*(m-2)<2) :
    0 < 2*(1-a*(m-3))+a*(m-4) ∧ a < 1-a*(m-3)+1 := by
  constructor <;> nlinarith

theorem competing_symbol (m a : ℝ) (hm : 5 ≤ m) (hg : 0 ≤ 1-a*(m-3))
    (ha : 0 ≤ a) : a*(m-1) ≤ 2 := by nlinarith

theorem quartic_window : (3:ℚ)/4*(4-1)>2 ∧ 1-3/4*(4-3:ℚ)>0 := by norm_num

theorem offshell_loss (a m : ℝ) :
    a*(m-1)-2*(a*(m-2)-1)-2 = a*(3-m) := by ring

theorem first_zoom (m a : ℝ) (h : a*(m-2)=2) (ha : 0<a) :
    a*(m-1)>2 ∧ a*(m-2)>1 := by constructor <;> nlinarith
end Audit
