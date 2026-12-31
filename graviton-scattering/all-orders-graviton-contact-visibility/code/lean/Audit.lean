import Mathlib.Basic.Real.Basic
import Mathlib.Algebra.Polynomial.Eval.Degree
import Mathlib.RingTheory.PrincipalIdealDomain
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity

open Polynomial
namespace Audit
set_option linter.unusedSectionVars false
set_option maxHeartbeats 600000

section Visibility
-- Hard chart: two by two elimination, weights and balanced shifts.
theorem solve_first (a b c d x y : ℚ) :
    d*(a*x+b*y)-b*(c*x+d*y) = (a*d-b*c)*x := by ring

theorem solve_second (a b c d x y : ℚ) :
    a*(c*x+d*y)-c*(a*x+b*y) = (a*d-b*c)*y := by ring

theorem shear_conservation (a b x y z : ℚ) :
    (a+z*b)*x + b*(y-z*x) = a*x+b*y := by ring

theorem shear_minor (a b c d z : ℚ) :
    (a+z*b)*d-b*(c+z*d) = a*d-b*c := by ring

theorem mixed_weight (a b e : ℤ) (ha : a = 4+e) (hb : b = e-4) (h : 0 ≤ b) :
    4 ≤ e ∧ a+b=2*e := by omega

theorem mixed_growth (a b e d : ℤ) (ha : a = 4+e) (hb : b = e-4) (h : 0 ≤ b)
    (hd : a+b=2*d) : 4 ≤ d := by omega

theorem same_weight (a b e d : ℤ) (ha : a = 4+e) (hb : b = 4+e)
    (hd : a+b=2*d) : a=d ∧ b=d ∧ -e=4-d := by omega

theorem forward_threshold (raw d : ℕ) (h : raw=d+4) : 8 ≤ raw ↔ 4 ≤ d := by omega

theorem reverse_threshold (raw d : ℕ) (h : d=raw+4) : 4 ≤ d := by omega

theorem degree_budget (d i j r : ℕ) (h : 2*d ≤ 8+2*i+2*j) (s : i+j ≤ 2*r) :
    d ≤ 4+2*r := by omega

theorem strict_budget (d m r : ℕ) (h : 4 ≤ m) (u : d ≤ 4+2*r) :
    d < 2*r+2*m-2 := by omega

theorem pure_sharp (d r : ℕ) (h : 4 ≤ d) (u : d ≤ 4+2*r) (z : r=0) :
    d = 4 := by omega

-- Dimensions for the affine momentum chart and its boundary.
theorem full_dimension (m : ℤ) : 2*m+2*(m-2)=4*m-4 := by ring

theorem rank_one_boundary (m : ℤ) (h : 4 ≤ m) : (m+1)+2*(m-1) < 4*m-4 := by omega

theorem boundary_codim_two (m : ℤ) (h : 5 ≤ m) : (m+1)+2*(m-1) ≤ 4*m-6 := by omega

theorem zero_boundary (m : ℤ) (h : 4 ≤ m) : 2*m ≤ 4*m-6 := by omega

theorem singular_bound (m : ℤ) (h : 4 ≤ m) : 2*(m+1)-1 ≤ 4*m-7 := by omega

theorem four_boundary : (4+1 : ℤ)+2*(4-1)=4*4-5 := by norm_num

section Factors
variable {R : Type*} [CommRing R] [IsDomain R]

theorem clear_denominator {p u a : R} (k : ℕ) (hp : Prime p) (hu : ¬ p ∣ u)
    (h : p^k ∣ u*a) : p^k ∣ a := hp.pow_dvd_of_dvd_mul_left k hu h

theorem cancel_minor {p x y : R} (hp : Prime p) (h : p*x=p*y) : x=y :=
  mul_left_cancel₀ hp.ne_zero h

theorem separate_powers {p q : R} (n : ℕ) (hp : Prime p) (h : ¬ p ∣ q) :
    ¬ p ∣ q^n := fun hh => h (hp.dvd_of_dvd_pow hh)

theorem all_minor_powers (l : List R) (k : ℕ)
    (hp : ∀ p ∈ l, Prime p) (hd : l.Pairwise (fun p q => ¬ q ∣ p))
    (a : R) (ha : ∀ p ∈ l, p^k ∣ a) : l.prod^k ∣ a := by
  induction l generalizing a with
  | nil => simp
  | cons p l ih =>
    obtain ⟨b,hb⟩ := ha p (by simp)
    obtain ⟨sep,tail⟩ := List.pairwise_cons.mp hd
    have pr : ∀ q ∈ l, Prime q := fun q hq => hp q (by simp [hq])
    have div : ∀ q ∈ l, q^k ∣ b := by
      intro q hq
      apply clear_denominator k (pr q hq) (separate_powers k (pr q hq) (sep q hq))
      rw [← hb]
      exact ha q (by simp [hq])
    obtain ⟨c,hc⟩ := ih pr tail b div
    exact ⟨c, by rw [hb,hc,List.prod_cons,mul_pow,mul_assoc]⟩

theorem order_to_product (l : List R) (k : ℕ) (a : R)
    (hp : ∀ p ∈ l, Prime p) (hd : l.Pairwise (fun p q => ¬ q ∣ p))
    (localProof : ∀ p ∈ l, ∃ u, ¬ p ∣ u ∧ p^k ∣ u*a) :
    ∃ b, a=l.prod^k*b := by
  apply all_minor_powers l k hp hd a
  intro p h
  obtain ⟨u,hu,he⟩ := localProof p h
  exact clear_denominator k (hp p h) hu he

theorem hard_product (p q : R[X]) (k : ℕ) (h : p^k*q ≠ 0) :
    (p^k*q).natDegree=k*p.natDegree+q.natDegree := by
  rw [natDegree_mul (left_ne_zero_of_mul h) (right_ne_zero_of_mul h),natDegree_pow]

theorem hard_linear_list (l : List R) :
    ((l.map (fun x => X + C x)).prod : R[X]).natDegree = l.length ∧
    ((l.map (fun x => X + C x)).prod : R[X]) ≠ 0 := by
  induction l with
  | nil => simp
  | cons a t ih =>
    have hn : (X + C a : R[X]) ≠ 0 := by
      intro he
      have hh := natDegree_X_add_C a
      rw [he,natDegree_zero] at hh
      omega
    simp only [List.map_cons,List.prod_cons,List.length_cons]
    exact ⟨by rw [natDegree_mul hn ih.2,natDegree_X_add_C,ih.1,Nat.add_comm],
      mul_ne_zero hn ih.2⟩

theorem hard_bound (p b : R[X]) (m δ : ℕ) (hp : p.natDegree=m-2)
    (hne : p^(4-δ)*b ≠ 0) (hd : (p^(4-δ)*b).natDegree ≤ δ) :
    (4-δ)*(m-2)+b.natDegree ≤ δ := by rw [hard_product _ _ _ hne,hp] at hd; exact hd

theorem constant_quotient (q : R[X]) (h : q.natDegree=0) (x y : R) :
    q.eval x = q.eval y := by
  have hc := eq_C_of_natDegree_eq_zero h
  conv_lhs => rw [hc,eval_C]
  conv_rhs => rw [hc,eval_C]

theorem vandermonde_flip (a b c d e f g h i j : R) :
    (-a)*e*f*g*b*c*d*h*i*j = -(a*b*c*d*e*f*g*h*i*j) := by ring

theorem distinct_top (a b : R[X]) (hab : b.natDegree < a.natDegree) :
    (a+b).natDegree = a.natDegree := natDegree_add_eq_left_of_natDegree_lt hab

theorem top_coefficient (a : R) (b : ℕ) :
    (C a * X^b).coeff b = a := by rw [coeff_C_mul,coeff_X_pow]; simp

theorem other_coefficient (a : R) (b c : ℕ) (h : b ≠ c) :
    (C a * X^b).coeff c = 0 := by rw [coeff_C_mul,coeff_X_pow]; simp [Ne.symm h]

theorem nonzero_row (a : R) (b : ℕ) (t : R[X]) (h : t.coeff b=0) (ha : a ≠ 0) :
    C a*X^b + t ≠ 0 := by
  intro he
  have hh := congrArg (fun p : R[X] => p.coeff b) he
  simp [h,ha] at hh

end Factors

theorem six_exclusion (m δ q : ℕ) (hm : 6 ≤ m) (hδ : δ < 4)
    (h : (4-δ)*(m-2)+q ≤ δ) : False := by
  have h1 := Nat.mul_le_mul (show 1 ≤ 4-δ by omega) (show 4 ≤ m-2 by omega)
  omega

theorem five_saturation (δ q : ℕ) (hδ : δ < 4) (h : (4-δ)*3+q ≤ δ) :
    δ=3 ∧ q=0 ∧ 4-δ=1 := by omega

theorem bose_swap (a b c : ℚ) (sym : a*b=(-a)*c) (fixed : b=c) : a*b=0 := by
  rw [← fixed,neg_mul] at sym
  linarith

theorem five_kill (p b : ℚ[X]) (x y a : ℚ) (δ : ℕ) (h : δ < 4)
    (hp : p.natDegree=3) (hne : p^(4-δ)*b ≠ 0)
    (hd : (p^(4-δ)*b).natDegree ≤ δ) (sym : a*b.eval x=(-a)*b.eval y) :
    a*b.eval x=0 := by
  rw [hard_product _ _ _ hne,hp] at hd
  exact bose_swap _ _ _ sym (constant_quotient _ (five_saturation δ _ h hd).2.1 x y)

theorem four_pair_counts (a b c d e f w : ℤ) (h1 : a+b+c=w) (h2 : a+d+e=w)
    (h3 : b+d+f=w) (h4 : c+e+f=w) : a=f ∧ b=e ∧ c=d := by omega

theorem four_weight (r w : ℕ) (h : w=4+r) : 4 ≤ w := by omega

theorem channel_s2 (s t : ℚ) : s*t+s*(-s-t)+t*(-s-t) = -t^2-s*t-s^2 := by ring

theorem channel_s3 (s t : ℚ) : s*t*(-s-t) = -s*t^2-s^2*t := by ring

theorem distinct_leading (a b c d : ℕ) (h : a+b=c+d) (h' : 2*a+3*b=2*c+3*d) :
    a=c ∧ b=d := by omega

theorem four_threshold (a b : ℕ) (h : 4 ≤ 2*a+3*b) : 4 ≤ 2*(a+b) := by omega

theorem channel_degree (p q : ℚ[X]) (a b : ℕ) (hp : p.natDegree=2) (hq : q.natDegree=2)
    (hn : p^a*q^b ≠ 0) (hw : 4 ≤ 2*a+3*b) : 4 ≤ (p^a*q^b).natDegree := by
  rw [hard_product _ _ _ hn,natDegree_pow,hp,hq]
  have := four_threshold a b hw
  omega

theorem visibility_cases (m δ q a b : ℕ) (hm : 4 ≤ m)
    (h4 : m=4 → 4 ≤ 2*a+3*b ∧ 2*(a+b) ≤ δ)
    (h5 : m=5 → δ=3 → q=0 → False)
    (div : 5 ≤ m → δ < 4 → (4-δ)*(m-2)+q ≤ δ) : 4 ≤ δ := by
  by_contra hn
  have hl : δ < 4 := by omega
  by_cases hc : m=4
  · have := four_threshold a b (h4 hc).1
    exact hn (le_trans this (h4 hc).2)
  have he := div (by omega) hl
  by_cases hd : m=5
  · subst m
    obtain ⟨hδ,hq,_⟩ := five_saturation δ q hl he
    exact h5 rfl hδ hq
  exact six_exclusion m δ q (by omega) hl he
end Visibility


section Lattices
-- Saturation uses commuting maps on the ambient space, not commutativity of the symbol ring.
variable {E : Type*}

theorem intersection_saturation (t e : E ≃ E) (comm : ∀ x, t (e x) = e (t x))
    (V L : E → Prop) (back : ∀ x, V x → V (t.symm x)) (divide : ∀ x, L x → L (e.symm x))
    (x y : E) (hx : L x) (hy : V y) (eq : t x = e y) :
    ∃ z, V z ∧ L z ∧ x=e z := by
  have he : x=e (t.symm y) := t.injective (by rw [eq,comm,t.apply_symm_apply])
  refine ⟨t.symm y, back y hy, ?_, he⟩
  have := divide x hx
  rwa [he,e.symm_apply_apply] at this

theorem reduced_injection (e : E ≃ E) (L : E → Prop)
    (sat : ∀ y, L (e y) → L y) (x : E) (hx : L x) (y : E) (he : x=e y) :
    ∃ z, L z ∧ x=e z := ⟨y,sat _ (he ▸ hx),he⟩

theorem stable_saturation (e P : E → E) (comm : ∀ x, e (P x) = P (e x))
    (L : E → Prop) (stable : ∀ x, L x → L (P x)) (x : E) (hx : L (e x)) :
    L (e (P x)) := by rw [comm]; exact stable _ hx

theorem bounded_saturation (e : E → E) (B : E → Prop) (sat : ∀ y, B (e y) → B y)
    (n : ℕ) (x : E) (h : B (e^[n] x)) : B x := by
  induction n with
  | zero => exact h
  | succ n ih =>
    rw [Function.iterate_succ_apply'] at h
    exact ih (sat _ h)

theorem lattice_dual_reverse (pair : E → E → Prop) (X Y : E → Prop)
    (h : ∀ v, X v → Y v) (w : E) (hw : ∀ v, Y v → pair w v) :
    ∀ v, X v → pair w v := fun v hv => hw v (h v hv)

theorem dual_pullback (t : E → E) (V L G : E → Prop)
    (tv : ∀ x, V x → V (t x)) (tg : ∀ x, G x → L (t x))
    (x : E) (hx : V x ∧ G x) : V (t x) ∧ L (t x) := ⟨tv _ hx.1,tg _ hx.2⟩

theorem norm_cut (u a : ℤ) (h : 2*a+u ≥ 1) (h' : 2*(a-1)+u < 1) :
    1 ≤ 2*a+u ∧ 2*a+u ≤ 2 := by omega

theorem norm_defect (u : ℤ) (h : 1 ≤ u) (h' : u ≤ 2) : 0 ≤ 1+(1-u) := by omega

theorem even_defect : ∃ a : ℤ, 2*a+2 ≥ 1 ∧ 2*(a-1)+2 < 1 ∧ 2*a+2 ≠ 1 :=
  ⟨0,by norm_num⟩

theorem gr_integral (a : ℤ) (h : 2*a+1 ≥ 1) : 0 ≤ a := by omega

theorem gr_sandwich (a : ℤ) (inside : 0 ≤ a) (dual : a ≤ 1-a) : a=0 := by omega

theorem no_radical (L G dual : E → Prop) (t : E ≃ E) (integral : E → Prop)
    (inc : ∀ x, L x → G x) (anti : ∀ x, G x → dual x)
    (thin : ∀ x, dual x → L (t x))
    (orth : (∀ x, G x → L (t x)) → (∃ x, G x ∧ ¬ L x) →
      ∃ y, G y ∧ ¬ integral y ∧ dual (t.symm y))
    (self : ∀ y, L y → dual (t.symm y) → integral y) :
    ∀ x, L x ↔ G x := by
  intro x
  refine ⟨inc x,fun h => ?_⟩
  by_contra hn
  obtain ⟨y,_,hi,hd⟩ := orth (fun z hz => thin _ (anti z hz)) ⟨x,h,hn⟩
  have hh := thin _ hd
  rw [t.apply_symm_apply] at hh
  exact hi (self y hh hd)

-- Nilpotence exclusion in a definite inner product, in bilinear notation.
theorem square_skew_zero (ip : E → E → ℝ) (Z : E) (A : E → E)
    (definite : ∀ x, ip x x = 0 → x=Z) (hz : ∀ x, ip x Z = 0)
    (skew : ∀ x y, ip (A x) y = -ip x (A y)) (x : E) (h : A (A x)=Z) : A x=Z := by
  apply definite
  rw [skew,h,hz,neg_zero]

theorem nilpotence_descent (a : ℕ → Prop) (back : ∀ k, a (k+2) → a (k+1))
    (r : ℕ) (h : a (r+1)) : a 1 := by
  induction r with
  | zero => exact h
  | succ n ih => exact ih (back n h)

theorem offset_bound (r c : ℕ) (h : ∀ s, s*r ≤ s+c) : r ≤ 1 := by
  have h1 := h (c+1)
  by_contra he
  have := Nat.mul_le_mul_left (c+1) (show 2 ≤ r by omega)
  omega

theorem spectral_gap (x y : ℚ) (h : x ≠ y) (z : ℚ) (hz : (x-y)*z=0) :
    z=0 := (mul_eq_zero.mp hz).resolve_left (sub_ne_zero.mpr h)

theorem sylvester_scalar (x y z : ℚ) (h : x ≠ y) :
    z+(x-y)*(-z/(x-y))=0 := by
  rw [mul_div_cancel₀ _ (sub_ne_zero.mpr h)]
  ring

theorem rank_drop_curve (q : ℕ) (e u : ℚ) :
    ¬ (e^q-e^q)*u=1 := by simp

theorem unbounded_inverse (q c : ℕ) (hq : 0 < q) :
    ∃ j, c < j ∧ j*q > c := by
  refine ⟨c+1,by omega,?_⟩
  have := Nat.mul_le_mul_left (c+1) hq
  omega
end Lattices

section Symbols
variable {R : Type*} [Ring R]
-- Commutator conventions: [b,d] = b*d - d*b.
theorem scalar_top_cancels (a b : R) (h : Commute a b) : a*b-b*a=0 :=
  sub_eq_zero.mpr h

theorem bracket_leibniz (a b c : R) :
    a*(b*c)-(b*c)*a=(a*b-b*a)*c+b*(a*c-c*a) := by noncomm_ring

theorem bracket_jacobi (a b c : R) :
    a*(b*c-c*b)-(b*c-c*b)*a =
    (a*b-b*a)*c-c*(a*b-b*a)+b*(a*c-c*a)-(a*c-c*a)*b := by noncomm_ring

theorem log_second (b db dc : R) :
    2*(dc-db*b)=(2*dc-db*b-b*db)+(b*db-db*b) := by noncomm_ring

theorem reciprocal_second (b c : R) : c+b*(-b)+(b*b-c)=0 := by noncomm_ring

theorem change_frame (a w d v : R) (h : w*v=1) :
    ((d+w*a)*v) = d*v + w*a*v ∧ (w*v)*a=a := by
  exact ⟨by noncomm_ring,by rw [h,one_mul]⟩

theorem trace_shift (b d u v : R) (h1 : Commute u d) (h2 : Commute b v)
    (h3 : Commute u v) : (b+u)*(d+v)-(d+v)*(b+u)=b*d-d*b := by
  simp only [add_mul,mul_add,h1.eq,h2.eq,h3.eq]
  noncomm_ring

theorem two_sided_similarity (a b c : R) (h : c*b=1) :
    (b*a*c)*(b*a*c)=b*(a*a)*c := by
  calc
    _ = b*a*(c*b)*a*c := by noncomm_ring
    _ = _ := by rw [h]; noncomm_ring

theorem moyal_loss (u v j : ℤ) (hj : 1 ≤ j) : u+v-j ≤ u+v-1 := by omega

theorem quadratic_top (j : ℕ) (h : 0 < j) : (1:ℤ)+1-j ≤ 1 := by omega

theorem scalar_comm_order (u v w : ℤ) (hu : u ≤ 1) (hw : w ≤ u+v-1) :
    w ≤ v := by omega

theorem transport_order (w r : ℤ) (h : w ≤ r+1-1) : w ≤ r := by omega

theorem induced_frame_order (M N j : ℕ) (h : M ≤ 2*N) (hj : j < M) :
    j < 2*N := by omega

theorem low_product (N a b : ℕ) (ha : N ≤ a) (hb : N ≤ b) (h : a+b < 2*N) :
    False := by omega

theorem only_square (N a b : ℕ) (ha : N ≤ a) (hb : N ≤ b) (h : a+b=2*N) :
    a=N ∧ b=N := by omega

theorem length_cost (M : ℕ) (l : List ℕ) (h : ∀ j ∈ l, M ≤ 2*j) :
    l.length*M ≤ 2*l.sum := by
  induction l with
  | nil => simp
  | cons a t ih =>
    have h1 := h a (by simp)
    have h2 := ih (fun j hj => h j (by simp [hj]))
    simp only [List.length_cons,List.sum_cons,Nat.add_mul,Nat.one_mul,Nat.mul_add]
    omega

theorem product_cap (M : ℕ) (l : List ℕ) (hM : 0 < M) (h : ∀ j ∈ l, M ≤ 2*j)
    (hs : l.sum ≤ M) : l.length ≤ 2 :=
  Nat.le_of_mul_le_mul_right ((length_cost M l h).trans (Nat.mul_le_mul_left 2 hs)) hM
end Symbols


section Rotation
def area (x y u v : ℝ) := x*v-y*u
def norm2 (x y : ℝ) := x*x+y*y

theorem helicity_gap : (2 : ℤ)-(-2)=4 := by norm_num

theorem split_real (a d : ℝ) :
    (a+d)/2+(a-d)/2=a ∧ (a+d)/2-(a-d)/2=d := by constructor <;> ring

-- The two components of R B Rᵀ with B = [[x,y],[y,-x]].
theorem spin_double_x (c s x y : ℝ) :
    (c*x-s*y)*c-(c*y+s*x)*s=(c*c-s*s)*x-2*c*s*y := by ring

theorem spin_double_y (c s x y : ℝ) :
    (c*x-s*y)*s+(c*y+s*x)*c=2*c*s*x+(c*c-s*s)*y := by ring

theorem doubled_unit (c s : ℝ) (h : c*c+s*s=1) :
    (c*c-s*s)^2+(2*c*s)^2=1 := by
  calc
    _ = (c*c+s*s)^2 := by ring
    _ = _ := by rw [h]; norm_num

theorem rotation_area (c s x y u v : ℝ) (h : c*c+s*s=1) :
    area (c*x-s*y) (s*x+c*y) (c*u-s*v) (s*u+c*v)=area x y u v := by
  unfold area
  linear_combination (x*v-y*u)*h

theorem comm_area (x y u v : ℝ) :
    (x*v-y*u)-(u*y-v*x) = 2*area x y u v := by unfold area; ring

theorem charge_term (x y u v rate : ℝ) :
    area x y (u-4*rate*y) (v+4*rate*x)=area x y u v + 4*rate*norm2 x y := by
  unfold area norm2
  ring

theorem negative_charge (x y u v rate : ℝ) :
    area x y (u+4*rate*y) (v-4*rate*x)=area x y u v - 4*rate*norm2 x y := by
  unfold area norm2
  ring

theorem rate_inverse (x y u v a : ℝ) :
    (u-a*y)+a*y=u ∧ (v+a*x)-a*x=v := by constructor <;> ring

theorem laurent_top (a b : ℤ) (h : b ≤ a) : b+a < 2*a+1 := by omega

theorem norm2_nonneg (x y : ℝ) : 0 ≤ norm2 x y := by
  unfold norm2
  nlinarith [sq_nonneg x,sq_nonneg y]

theorem norm2_zero (x y : ℝ) (h : norm2 x y = 0) : x=0 ∧ y=0 := by
  unfold norm2 at h
  constructor <;> nlinarith [sq_nonneg x,sq_nonneg y]

theorem affine_slope (a b : ℝ) (h : ∀ t : ℝ, 0 ≤ a*t+b) : a=0 := by
  by_contra hn
  have hh := h ((-1-b)/a)
  rw [mul_div_cancel₀ _ hn] at hh
  linarith

theorem affine_square_slope (a b : ℝ) (x y : ℝ → ℝ)
    (h : ∀ t, a*t+b=4*norm2 (x t) (y t)) : a=0 := by
  apply affine_slope a b
  intro t
  rw [h]
  exact mul_nonneg (by norm_num) (norm2_nonneg _ _)

-- Finite-order jet descent. P k means that a nonnegative derivative admits
-- a primitive of order k. The zero stage is the constant primitive.
theorem jet_descent (P : ℕ → Prop) (n : ℕ) (h : P n)
    (lower : ∀ i, P (i+1) → P i) : P 0 := by
  induction n with
  | zero => exact h
  | succ n ih => exact ih (lower _ h)

theorem no_charged_top (x y : ℝ) (P : ℕ → Prop) (n : ℕ) (h : P n)
    (lower : ∀ i, P (i+1) → P i) (base : P 0 → 4*norm2 x y=0)
    (hn : x ≠ 0 ∨ y ≠ 0) : False := by
  have e := base (jet_descent P n h lower)
  have f := norm2_zero x y (by linarith)
  exact hn.elim (fun hx => hx f.1) (fun hy => hy f.2)

theorem strictly_late (M N : ℕ) (obstruction : 2*N < M → False) : M ≤ 2*N := le_of_not_gt obstruction

theorem neutral_exact (f g h i : ℝ) : area f h g i=(g*h+f*i)-2*g*h := by
  unfold area
  ring

theorem pauli_cubic_x (x y u v : ℝ) :
    2*(x*u+y*v)*x-(x*x+y*y)*u=(2*(x*u+y*v)*x+(x*x+y*y)*u)-2*(x*x+y*y)*u := by ring

theorem cubic_parts (f g h i : ℝ) :
    f^2*i-g^3=(2*f*g*h+f^2*i)-(g^3+2*f*g*h) := by ring

theorem gaussian_scale (a b : ℝ) :
    2*((-2*a)^2+(-2*b)^2)=8*(a^2+b^2) := by ring

theorem neutral_signal (a b : ℝ) (ha : a ≠ 0) : 0 < 8*(a^2+b^2) := by
  nlinarith [sq_pos_of_ne_zero ha,sq_nonneg b]
end Rotation

section Rational
variable {R : Type*} [CommRing R] [IsDomain R]
-- A pole in a reduced fraction cannot disappear under a total jet derivative.
theorem denom_divides (p q dp dq w : R)
    (h : dp*q-p*dq=w*q^2) : q ∣ p*dq := by
  exact ⟨dp-w*q,by linear_combination -h⟩

theorem pole_forces_invariance (p q dp dq w : R)
    (h : dp*q-p*dq=w*q^2) (coprime : ∀ x, q ∣ p*x → q ∣ x) : q ∣ dq :=
  coprime _ (denom_divides p q dp dq w h)

theorem no_pole (p q dp dq w : R)
    (h : dp*q-p*dq=w*q^2) (coprime : ∀ x, q ∣ p*x → q ∣ x)
    (noDarboux : q ∣ dq → IsUnit q) : IsUnit q :=
  noDarboux (pole_forces_invariance _ _ _ _ _ h coprime)

theorem no_darboux_partial (q r : R[X]) (hr : r ≠ 0) (h : r.natDegree < q.natDegree) :
    ¬ q ∣ r := by
  intro hd
  exact (not_le.mpr h) (natDegree_le_of_dvd hd hr)

theorem no_constant_mode (p q : R) (hq : q ≠ 0) (h : q*p=0) :
    p=0 := (mul_eq_zero.mp h).resolve_left hq

theorem shell_zero (a q b : R) (h : a=q*b) (hz : q=0) : a=0 := by rw [h,hz,zero_mul]

theorem transport_remainder (a b δ u v : R) (h : a+b=δ*u) (e : b=δ*v) :
    a=δ*(u-v) := by rw [e] at h; rw [mul_sub,← h,add_sub_cancel_right]

theorem subprincipal_correction (q r a b : R) :
    (q+r)*(a+b) = q*a+(q*b+r*a)+r*b := by ring

theorem flat_top (d v : ℕ) (h : v+1=d) (hv : v ≤ 2) : d ≤ 3 := by omega

theorem weight_separation (m r s : ℕ) (h : 2*m+2*r=2*m+2*s) : r=s := by omega

theorem first_contact (m : ℕ) (h : 4 ≤ m) : 2 ≤ m-2 ∧ m-2+2=m := by omega

theorem clash (d : ℕ) (high : 4 ≤ d) (low : d ≤ 3) : False := by omega

theorem all_orders {V : Type*} [Zero V] (c : ℕ → ℕ → V) (degree : ℕ → ℕ → ℕ)
    (visible : ∀ m r, 4 ≤ m → c m r ≠ 0 → 4 ≤ degree m r)
    (frame : ∀ m, 4 ≤ m → (∀ j, 4 ≤ j → j < m → ∀ s, c j s=0) →
      ∀ r, degree m r ≤ 3) : ∀ m, 4 ≤ m → ∀ r, c m r=0 := by
  intro m
  induction m using Nat.strong_induction_on with
  | _ m ih =>
    intro hm r
    by_contra hn
    exact clash _ (visible m r hm hn) (frame m hm (fun j hj lt => ih j lt hj) r)
end Rational


section Extension
-- Abstract completeness and the essential epsilon-adic proof of injectivity.
theorem infinite_division {A B : Type*} [Zero A] [Zero B]
    (e : A → A) (f : A → B) (sep : ∀ a, (∀ n : ℕ, ∃ b, a=e^[n] b) → a=0)
    (step : ∀ a, f a=0 → ∃ b, a=e b ∧ f b=0) (a : A) (ha : f a=0) : a=0 := by
  apply sep
  intro n
  induction n generalizing a with
  | zero => exact ⟨a,rfl⟩
  | succ n ih =>
    obtain ⟨b,hb,hz⟩ := step a ha
    obtain ⟨c,hc⟩ := ih b hz
    exact ⟨c,by rw [Function.iterate_succ_apply',hb,hc]⟩

theorem dual_specialization {A : Type*} (zero fiber : A → Prop) (lift : A → A)
    (sectionLaw : ∀ a, fiber a → zero (lift a)) (reduce : A → A)
    (retract : ∀ a, fiber a → reduce (lift a)=a) :
    ∀ a, fiber a → ∃ b, zero b ∧ reduce b=a :=
  fun a h => ⟨lift a,sectionLaw a h,retract a h⟩

-- The leading growth contradiction can be applied in half steps.
theorem weighted_no_hiding (r c : ℕ) (h : ∀ j, j*r ≤ 2*j+c) : r ≤ 2 := by
  have hh := h (c+1)
  by_contra hn
  have := Nat.mul_le_mul_left (c+1) (show 3 ≤ r by omega)
  omega

theorem valuation_difference (p q : ℤ) (h : p ≤ q) :
    2*p ≤ p+q ∧ p+q ≤ 2*q := by omega

theorem cross_valuation (p q a : ℤ) (h : 2*a ≥ p+q) (hp : 1 ≤ p) (hq : 1 ≤ q) :
    1 ≤ a := by omega

theorem transfer_defect (u v : ℤ) (h : 1 ≤ u) (h' : u ≤ 2) (hv : u+v ≥ 1) :
    0 ≤ v+1 := by omega

theorem norm_square_shift (u a : ℤ) (h : u+2*a=1) (b : ℤ) :
    u+2*b≥1 ↔ b≥a := by omega

theorem signed_skew (a b : ℝ) (h : -a+b=0) : a=b := by linarith

theorem circular_obstruction : ∃ a b : ℝ, a+b=0 ∧ a ≠ b :=
  ⟨1,-1,by norm_num⟩

-- Explicit anisotropy for the two real transverse components.
theorem gr_residue (x y : ℝ) (hne : x ≠ 0 ∨ y ≠ 0) : 0 < norm2 x y := by
  refine lt_of_le_of_ne (norm2_nonneg _ _) ?_
  intro h
  obtain ⟨hx,hy⟩ := norm2_zero _ _ h.symm
  exact hne.elim (fun f => f hx) (fun f => f hy)

theorem subspace_orthogonal (x y : ℝ) (hne : x ≠ 0 ∨ y ≠ 0) :
    x*(-y)+y*x=0 ∧ 0 < norm2 (-y) x := by
  constructor
  · ring
  · have hh := gr_residue x y hne
    unfold norm2 at *
    nlinarith

-- Off-diagonal transport on a time-dependent shell, first two coefficients.
theorem lower_is_not_exact : ∃ q r a b : ℚ, q=0 ∧ q*b+r*a ≠ 0 :=
  ⟨0,1,1,0,by norm_num⟩

theorem shell_cancellation (q r a b : ℚ) (h : q+r=0) :
    q*a+(q*b+r*a)+r*b=0 := by
  rw [← subprincipal_correction,h,zero_mul]

theorem area_no_trace (x y u v s t : ℝ) :
    ((s+x)*v+y*(t-u))-((t+u)*y+v*(s-x))=2*area x y u v := by
  unfold area
  ring

theorem high_transport_induction (P : ℕ → Prop) (n : ℕ) (h : P n)
    (step : ∀ j, 2 < j → P j → P (j-1)) (hn : 2 ≤ n) : P 2 := by
  induction n with
  | zero => omega
  | succ n ih =>
    by_cases h2 : n+1=2
    · rwa [← h2]
    · exact ih (step (n+1) (by omega) h) (by omega)
end Extension

section Joined
-- The chart maps and symmetry law are inputs. The product, growth obstruction,
-- exceptional power, and final cancellation are proved simultaneously.
theorem one_chirality_obstruction {R : Type*} [CommRing R] [IsDomain R]
    (l : List R) (a : R) (m δ : ℕ) (hm : 5 ≤ m)
    (prime : ∀ p ∈ l, Prime p) (sep : l.Pairwise (fun p q => ¬ q ∣ p))
    (localProof : δ < 4 → ∀ p ∈ l, ∃ u, ¬ p ∣ u ∧ p^(4-δ) ∣ u*a)
    (chart : R →+* ℚ[X]) (full : chart a ≠ 0)
    (growth : (chart a).natDegree ≤ δ) (prod : (chart l.prod).natDegree=m-2)
    (swap : m=5 → ∀ b, a=l.prod*b →
      ∃ x y u : ℚ, u*(chart b).eval x ≠ 0 ∧ u*(chart b).eval x=(-u)*(chart b).eval y) :
    4 ≤ δ := by
  by_contra hn
  have hc : δ < 4 := by omega
  obtain ⟨b,hb⟩ := order_to_product l (4-δ) a prime sep (localProof hc)
  rw [hb,map_mul,map_pow] at full growth
  have bound := hard_bound _ _ m δ prod full growth
  by_cases hf : m=5
  · subst m
    obtain ⟨_,hq,hk⟩ := five_saturation δ _ hc bound
    rw [hk,pow_one] at hb
    obtain ⟨x,y,u,hne,hs⟩ := swap rfl b hb
    exact hne (bose_swap _ _ _ hs (constant_quotient _ hq x y))
  · exact six_exclusion m δ _ (by omega) hc bound

theorem reduced_numerator {R : Type*} [CommRing R] [IsDomain R]
    (p u n : R) (hp : Prime p) (hn : ¬ p ∣ n) (hu : ¬ p ∣ u) :
    ¬ p ∣ u*n := fun h => (hp.dvd_or_dvd h).elim hu hn

theorem affine_constant (a b : ℝ) (h : ∀ t : ℝ, a*t+b=0) :
    a=0 ∧ b=0 := by
  have h0 := h 0
  have h1 := h 1
  constructor <;> linarith

theorem rate_nonvanishing (x y : ℝ) (h : x ≠ 0 ∨ y ≠ 0) : 4*norm2 x y ≠ 0 :=
  mul_ne_zero (by norm_num) (ne_of_gt (gr_residue x y h))

theorem first_jet_translation (a b c d t : ℝ) :
    (a+t*b)*(c+t*d)=a*c+t*(b*c+a*d)+t^2*b*d := by ring

theorem degree_fence (m r d v : ℕ) (hm : 4 ≤ m) (high : 4 ≤ d)
    (upper : d ≤ 4+2*r) (shell : d=v+1) :
    3 ≤ v ∧ v ≤ 3+2*r ∧ d < 2*r+2*m-2 := by omega
end Joined

section Residue
-- A rank-two positive residue subspace containing its orthogonal complement is full.
-- No orthogonal-complement dimension formula is assumed.
theorem plane_span (U : ℝ → ℝ → Prop)
    (lin : ∀ a b c d s t, U a b → U c d → U (s*a+t*c) (s*b+t*d))
    (a b c d : ℝ) (h1 : U a b) (h2 : U c d) (det : a*d-b*c ≠ 0) :
    ∀ x y, U x y := by
  intro x y
  let s := (d*x-c*y)/(a*d-b*c)
  let t := (a*y-b*x)/(a*d-b*c)
  have he : s*a+t*c=x := by dsimp [s,t]; rw [div_mul_eq_mul_div,div_mul_eq_mul_div,← add_div,div_eq_iff det]; ring
  have hf : s*b+t*d=y := by dsimp [s,t]; rw [div_mul_eq_mul_div,div_mul_eq_mul_div,← add_div,div_eq_iff det]; ring
  have h := lin a b c d s t h1 h2
  rwa [he,hf] at h

theorem definite_residue_sandwich (U : ℝ → ℝ → Prop)
    (lin : ∀ a b c d s t, U a b → U c d → U (s*a+t*c) (s*b+t*d))
    (thin : ∀ x y, (∀ a b, U a b → x*a+y*b=0) → U x y) :
    ∀ x y, U x y := by
  by_cases hn : ∃ a b, U a b ∧ (a ≠ 0 ∨ b ≠ 0)
  · obtain ⟨a,b,hu,hne⟩ := hn
    by_cases h : ∃ c d, U c d ∧ a*d-b*c ≠ 0
    · obtain ⟨c,d,hv,hd⟩ := h
      exact plane_span U lin a b c d hu hv hd
    · have hp : U (-b) a := by
        apply thin
        intro c d hv
        have hd : a*d-b*c=0 := by
          by_contra he
          exact h ⟨c,d,hv,he⟩
        linarith
      apply plane_span U lin a b (-b) a hu hp
      have hh := gr_residue a b hne
      unfold norm2 at hh
      linarith
  · intro x y
    apply thin
    intro a b hab
    have ha : a=0 := by
      by_contra h
      exact hn ⟨a,b,hab,Or.inl h⟩
    have hb : b=0 := by
      by_contra h
      exact hn ⟨a,b,hab,Or.inr h⟩
    simp [ha,hb]
end Residue

section Leading
-- Shift finite Laurent windows by a common power so the top has index n.
theorem coeff_at_bound (p q : ℝ[X]) (n : ℕ) (hp : p.natDegree ≤ n) (hq : q.natDegree ≤ n) :
    (p*q).coeff (n+n)=p.coeff n*q.coeff n := by
  by_cases h : p.natDegree=n
  · by_cases g : q.natDegree=n
    · have hh := coeff_mul_degree_add_degree p q
      rw [← coeff_natDegree,← coeff_natDegree (p:=q),h,g] at hh
      exact hh
    · have hv : (p*q).natDegree < n+n :=
        lt_of_le_of_lt natDegree_mul_le (by omega)
      rw [coeff_eq_zero_of_natDegree_lt hv,
        coeff_eq_zero_of_natDegree_lt (show q.natDegree < n by omega),mul_zero]
  · have hv : (p*q).natDegree < n+n := lt_of_le_of_lt natDegree_mul_le (by omega)
    rw [coeff_eq_zero_of_natDegree_lt hv,
      coeff_eq_zero_of_natDegree_lt (show p.natDegree < n by omega),zero_mul]

theorem area_top_extraction (p q u v : ℝ[X]) (n : ℕ)
    (hp : p.natDegree ≤ n) (hq : q.natDegree ≤ n)
    (hu : u.natDegree ≤ n) (hv : v.natDegree ≤ n) :
    (p*v-q*u+C (4:ℝ)*(X*(p*p+q*q))).coeff (n+n+1) =
      4*norm2 (p.coeff n) (q.coeff n) := by
  have low : (p*v-q*u).natDegree < n+n+1 := by
    refine lt_of_le_of_lt (natDegree_sub_le _ _) ?_
    have h1 : (p*v).natDegree ≤ n+n := natDegree_mul_le.trans (Nat.add_le_add hp hv)
    have h2 : (q*u).natDegree ≤ n+n := natDegree_mul_le.trans (Nat.add_le_add hq hu)
    omega
  rw [coeff_add,coeff_eq_zero_of_natDegree_lt low,zero_add,coeff_C_mul,coeff_X_mul,
    coeff_add,coeff_at_bound p p n hp hp,coeff_at_bound q q n hq hq]
  rfl

theorem charged_coefficient_not_zero (p q u v : ℝ[X]) (n : ℕ)
    (hp : p.natDegree ≤ n) (hq : q.natDegree ≤ n)
    (hu : u.natDegree ≤ n) (hv : v.natDegree ≤ n)
    (hn : p.coeff n ≠ 0 ∨ q.coeff n ≠ 0) :
    (p*v-q*u+C (4:ℝ)*(X*(p*p+q*q))).coeff (n+n+1) ≠ 0 := by
  rw [area_top_extraction _ _ _ _ n hp hq hu hv]
  exact rate_nonvanishing _ _ hn

theorem shell_finite_subtraction {A B : Type*} [AddCommGroup A] [AddCommGroup B]
    (δ : A →+ B) (bounded : ℕ → B → Prop) (poly : A → Prop)
    (sum : ∀ a b, poly a → poly b → poly (a+b)) (zero : poly 0)
    (lower : ∀ n v, bounded (n+1) v → ∃ q, poly q ∧ bounded n (v+δ q))
    (n : ℕ) (v : B) (h : bounded n v) :
    ∃ Q, poly Q ∧ bounded 0 (v+δ Q) := by
  induction n generalizing v with
  | zero => exact ⟨0,zero,by simpa using h⟩
  | succ n ih =>
    obtain ⟨q,hq,hb⟩ := lower n v h
    obtain ⟨Q,hQ,h0⟩ := ih (v+δ q) hb
    exact ⟨q+Q,sum _ _ hq hQ,by rw [map_add,← add_assoc]; exact h0⟩
end Leading

end Audit
