import Cls
namespace Obstruction
open Cls

theorem single_flip (a : ℝ) (h : 1-2*a=0) : a=1/2 := by linarith
theorem double_flip (a b c : ℝ) (ha : a=1/2) (hb : b=1/2) :
    1-2*(a+b-2*c)=4*c-1 := by rw [ha,hb]; ring
theorem pair_floor (u : ℝ) (h : 0≤4*u-1) : 1/4≤u := by linarith
theorem impossible_pair_model (n : ℕ) (hn : 4≤n) (c : Fin n → Fin n → ℝ)
    (diag : ∀ i, c i i=0) (sing : ∀ i, 1-2*∑ j, c i j=0)
    (dbl : ∀ i j, i ≠ j → 0 ≤ 1-2*((∑ k, c i k)+(∑ k, c j k)-2*c i j)) : False := by
  have row : ∀ i, ∑ j, c i j=1/2 := fun i => single_flip _ (sing i)
  have hh : ∀ i j, i ≠ j → 0 ≤ 4*c i j-1 := by
    intro i j h
    rw [← double_flip _ _ _ (row i) (row j)]
    exact dbl i j h
  have := at_most_three n c (by omega) diag row hh
  omega
theorem cut_positive (s : ℝ) (u : ℝ) (hu : 0≤u) (h : s ≠ 0) : 0 < (s^2+u)/4 := by positivity
theorem zero_cut (s u : ℝ) (hu : 0≤u) (h : (s^2+u)/4=0) : s=0 ∧ u=0 := by
  constructor <;> nlinarith [sq_nonneg s]
theorem cut_decomposition (a b c : ℝ) :
    ((a+b+c)^2+(a+c)^2+b^2)/4=(a^2+b^2+c^2+a*b+b*c+2*a*c)/2 := by ring
theorem adjacent_merged (a b c : ℝ) : (b-a)+(c-b)=c-a := by ring
theorem branch_unit (a b e f : ℂ) (h : a^2-b^2=f-e) (hne : e ≠ f) : a+b ≠ 0 := by
  intro z
  apply hne
  linear_combination h - (a-b)*z
theorem pole_gap (d n : ℕ) (hn : 4≤n) : 1 < d+n/2 := by omega
theorem no_polynomial_primitive (n d : ℕ) (hn : 4≤n) (h : d+n/2≤1) : False :=
  (not_lt.mpr h) (pole_gap d n hn)
theorem trace_descent (a b n : ℂ) (hn : n ≠ 0) (h : a=n*b) : a/n=b := by rw [h]; field_simp
theorem resonance_factor (n m : ℕ) (hm : 1≤m) (hn : m≤n) : 0<2*n-1 := by omega
theorem transport_solve (l m f u g : ℝ) (hm : m ≠ 0) (hf : f ≠ 0)
    (h : (2*l-1)*u=f*(l-2*m^2*g)) : g=(l*f-(2*l-1)*u)/(2*m^2*f) := by
  rw [eq_div_iff (by positivity)]
  linear_combination h
theorem primitive_pair (x y : ℂ) (hx : x ≠ 0) (hy : y ≠ 0) :
    (y/(2*x)+x/(2*y))/4=(x^2+y^2)/(8*x*y) := by field_simp; ring
theorem distinct_four (a b c d : ℝ) (ha : 0<a) (hb : 0<b) (hc : 0<c) (hd : 0<d) :
    0 < (a^2*c^2+b^2*d^2)/(16*a*b*c*d) := by positivity
theorem odd_two_turns (A B L J : ℂ) (hj : J ≠ 0)
    (h : A*L+B=-(A*(L-J)+B)) (k : A*(L-J)+B=-(A*(L-2*J)+B)) : A=0 ∧ B=0 := by
  have z : A*J=0 := by linear_combination (h-k)/2
  have t := (mul_eq_zero.mp z).resolve_right hj
  subst A
  exact ⟨rfl, by linear_combination h/2⟩
theorem even_turn (A B L J : ℂ) (hj : J ≠ 0) (h : A*L+B=A*(L-J)+B) : A=0 := by
  have z : A*J=0 := by linear_combination h
  exact (mul_eq_zero.mp z).resolve_right hj
theorem wave_antisym (a b c : ℂ) (h : a= -b) (h' : b=c) : a= -c := by rw [h,h']
theorem angular_gap (x y q : ℝ) :
    (x-q*y)^2-(1-q^2)*(1-y^2)=x^2+y^2-1+q^2-2*q*x*y := by ring
theorem odd_potential (x r q y : ℝ) (hr : r ≠ 0) (h : x-q*y+r ≠ 0)
    (e : r^2=(x-q*y)^2-(1-q^2)*(1-y^2)) :
    (1+(x-q*y)/r)/2-1=(1-q^2)*(1-y^2)/(2*r*(x-q*y+r)) := by
  field_simp
  linear_combination -e
theorem finite_part (q y c : ℝ) : (-2*q*y)^2-2*c*(1-y^2) = 4*q^2*y^2-2*c+2*c*y^2 := by ring
theorem residual_dual (r v G B : ℝ) (hG : 0<G) (hB : 0<B) :
    2*r*v-G*v^2/B ≤ B*r^2/G := by
  field_simp
  nlinarith [sq_nonneg (B*r-G*v)]
theorem wronskian (j : ℝ) : (-j-1)-j=-(2*j+1) := by ring
theorem norm_22 : (5:ℚ)*2*(1-2/3+1/5)=16/3 := by norm_num
theorem norm_21 : (5:ℚ)*2*(1/3-1/5)=4/3 := by norm_num
theorem norm_11 : (3:ℚ)*2*(1-1/3)=4 := by norm_num
end Obstruction
#print axioms Obstruction.single_flip
#print axioms Obstruction.double_flip
#print axioms Obstruction.pair_floor
#print axioms Obstruction.impossible_pair_model
#print axioms Obstruction.cut_positive
#print axioms Obstruction.zero_cut
#print axioms Obstruction.cut_decomposition
#print axioms Obstruction.adjacent_merged
#print axioms Obstruction.branch_unit
#print axioms Obstruction.pole_gap
#print axioms Obstruction.no_polynomial_primitive
#print axioms Obstruction.trace_descent
#print axioms Obstruction.resonance_factor
#print axioms Obstruction.transport_solve
#print axioms Obstruction.primitive_pair
#print axioms Obstruction.distinct_four
#print axioms Obstruction.odd_two_turns
#print axioms Obstruction.even_turn
#print axioms Obstruction.wave_antisym
#print axioms Obstruction.angular_gap
#print axioms Obstruction.odd_potential
#print axioms Obstruction.finite_part
#print axioms Obstruction.residual_dual
#print axioms Obstruction.wronskian
#print axioms Obstruction.norm_22
#print axioms Obstruction.norm_21
#print axioms Obstruction.norm_11
