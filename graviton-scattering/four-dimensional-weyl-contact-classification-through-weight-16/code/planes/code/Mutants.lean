import Mathlib.Algebra.Star.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.Finset.NatAntidiagonal
import Mathlib.Topology.Order.IntermediateValue
import Mathlib.Topology.Instances.Real.Lemmas
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FinCases
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.NoncommRing

namespace Rigid
open Set

section Rows
variable {R : Type*} [Ring R] [StarRing R]

def definite (R : Type*) [Ring R] [StarRing R] :=
  ∀ a b : R, a * star a + b * star b = 0 → a = 0 ∧ b = 0

def upper (p : ℕ → R) (n : ℕ) := ∀ j, n < j → p j = 0

def rowCoeff (p q : ℕ → R) (m : ℕ) :=
  ∑ t ∈ Finset.antidiagonal m, (p t.1 * star (p t.2) + q t.1 * star (q t.2))

theorem diagonal_only (n i j : ℕ) (h : i+j=n+n) (e : (i,j) ≠ (n,n)) :
    n < i ∨ n < j := by
  simp only [ne_eq, Prod.mk.injEq] at e
  omega

theorem top_convolution {p q : ℕ → R} {n : ℕ} (a : upper p n) (b : upper q n) :
    rowCoeff p q (n+n) = p n * star (p n) + q n * star (q n) := by
  unfold rowCoeff
  rw [Finset.sum_eq_single (n,n)]
  · rintro ⟨i,j⟩ h e
    have hij : i + j = n+n := Finset.mem_antidiagonal.mp h
    rcases diagonal_only n i j hij e with h' | h'
    · simp [a i h', b i h']
    · simp [a j h', b j h']
  · exact fun h => False.elim (h (Finset.mem_antidiagonal.mpr rfl))

omit [StarRing R] in
theorem lower_degree {p : ℕ → R} {n : ℕ} (h : upper p (n+1)) (e : p (n+1) = 0) :
    upper p n := by
  intro j hj
  rcases Nat.eq_or_lt_of_le (show n+1 ≤ j by omega) with rfl | hh
  · exact e
  · exact h j hh

theorem skew_unitary_row (pos : definite R) {p q : ℕ → R}
    (unit : ∀ j, 0 < j → rowCoeff p q j = 0)
    (n : ℕ) (a : upper p n) (b : upper q n) : upper p 0 ∧ upper q 0 := by
  induction n with
  | zero => exact ⟨a,b⟩
  | succ n ih =>
    have e := unit ((n+1)+(n+1)) (by omega)
    rw [top_convolution a b] at e
    obtain ⟨u,v⟩ := pos _ _ e
    exact ih (lower_degree a u) (lower_degree b v)

theorem skew_single (pos : definite R) (a : R) (h : a * star a = 0) : a = 0 :=
  (pos a 0 (by simp [h])).1

omit [StarRing R] in
theorem congruence_cancel (a b c : R) (h : c*a=1) (g : a*b=0) : b=0 := by
  calc b = c*a*b := by rw [h, one_mul]
       _ = 0 := by rw [mul_assoc, g, mul_zero]

omit [StarRing R] in
theorem descend_inverse (a x y : R) (inv : y*a=1) (pole : a*x=0) : x=0 :=
  congruence_cancel a x y inv pole

omit [StarRing R] in
theorem zero_principal_kernel (a b x y : R) (v : b*a=1)
    (h : a*x=a*y) : x=y := by
  have t := congruence_cancel a (x-y) b v (by rw [mul_sub,h,sub_self])
  exact sub_eq_zero.mp t

theorem transport_star (a b : R) : (a*b)*star (a*b) = a*(b*star b)*star a := by
  rw [star_mul]; simp only [mul_assoc]

theorem skew_commutator (a b : R) (ha : star a = a) (hb : star b = b) :
    star (a*b-b*a) = -(a*b-b*a) := by simp [star_mul,ha,hb]

theorem unitary_leading_impossible (pos : definite R) (a b : R)
    (h : a ≠ 0 ∨ b ≠ 0) : a*star a+b*star b ≠ 0 := by
  intro e
  obtain ⟨u,v⟩ := pos a b e
  exact h.elim (fun f => f u) (fun f => f v)

-- Ordered lift. W = [[-p,1-p p*],[1,p*]] and V = [[-p*,1-p* p],[1,p]].
def act (p : R) (v : R × R) : R × R :=
  (-p*v.1+(1-p*star p)*v.2,v.1+star p*v.2)

theorem ordered_inverse (p : R) (v : R × R) : act (star p) (act p v)=v := by
  apply Prod.ext <;> simp only [act,star_star] <;> noncomm_ring

theorem ordered_reverse (p : R) (v : R × R) : act p (act (star p) v)=v := by
  simpa using ordered_inverse (star p) v

theorem ordered_kernel (p : R) (v : R × R) (h : act p v=0) : v=0 := by
  rw [← ordered_inverse p v,h]
  simp [act]

theorem ordered_gram11 (p : R) : star (-p)*(-p)+star (1:R)*1 = 1+star p*p := by
  simp [add_comm]

theorem ordered_gram12 (p : R) :
    star (-p)*(1-p*star p)+star (1:R)*star p=star p*p*star p := by
  simp only [star_neg,star_one];noncomm_ring

theorem ordered_gram21 (p : R) :
    star (1-p*star p)*(-p)+star (star p)*1=p*star p*p := by
  simp only [star_sub,star_mul,star_star,star_one];noncomm_ring

theorem ordered_gram22 (p : R) :
    star (1-p*star p)*(1-p*star p)+star (star p)*star p =
      1-p*star p+(p*star p)^2 := by
  simp only [star_sub,star_mul,star_star,star_one];noncomm_ring

theorem ordered_definite (pos : definite R) (p : R) (v : R × R)
    (h : star (act p v).1*(act p v).1+star (act p v).2*(act p v).2=0) : v=0 := by
  apply ordered_kernel p
  obtain ⟨a,b⟩ := pos (star (act p v).1) (star (act p v).2) (by simpa using h)
  exact Prod.ext (by simpa using congrArg star a) (by simpa using congrArg star b)

end Rows

section Energy

def detH (a b x y : ℝ) := a*b - x^2 - y^2
def formH (a b x y r s t u : ℝ) :=
  a*(r^2+s^2)+b*(t^2+u^2)+2*(r*(x*t-y*u)+s*(x*u+y*t))

theorem square_completion (a b x y r s t u : ℝ) :
    a * formH a b x y r s t u =
    (a*r+x*t-y*u)^2+(a*s+x*u+y*t)^2+detH a b x y*(t^2+u^2) := by
  unfold formH detH; ring

theorem positive_pair (x y : ℝ) (h : x ≠ 0 ∨ y ≠ 0) : 0 < x^2+y^2 := by
  rcases h with hx|hy
  · exact add_pos_of_pos_of_nonneg (sq_pos_of_ne_zero hx) (sq_nonneg y)
  · exact add_pos_of_nonneg_of_pos (sq_nonneg x) (sq_pos_of_ne_zero hy)

theorem sylvester (a b x y r s t u : ℝ) (ha : 0 < a) (hd : 0 < detH a b x y)
    (hv : (r ≠ 0 ∨ s ≠ 0) ∨ (t ≠ 0 ∨ u ≠ 0)) : 0 < formH a b x y r s t u := by
  by_cases h : t ≠ 0 ∨ u ≠ 0
  · have hh := mul_pos hd (positive_pair t u h)
    have hmul : 0 < a*formH a b x y r s t u := by
      rw [square_completion]
      exact add_pos_of_nonneg_of_pos (add_nonneg (sq_nonneg _) (sq_nonneg _)) hh
    exact pos_of_mul_pos_right hmul ha.le
  · have hp := positive_pair r s (hv.resolve_right h)
    push Not at h
    simpa [formH,h.1,h.2] using mul_pos ha hp

theorem positive_pivot (a b x y : ℝ) (h : 0 < detH a b x y) : a ≠ 0 := by
  intro e; subst a; unfold detH at h; nlinarith [sq_nonneg x, sq_nonneg y]

theorem trailing_positive (a b x y : ℝ) (h : 0 < detH a b x y) (ha : 0 < a) : 0 < b := by
  apply pos_of_mul_pos_right _ ha.le
  unfold detH at h; nlinarith [sq_nonneg x,sq_nonneg y]

theorem signature_continuity {f : ℝ → ℝ} (hc : Continuous f) (h0 : 0 < f 0)
    (hn : ∀ x ∈ Icc (0:ℝ) 1, f x ≠ 0) (t : ℝ) (ht : t ∈ Icc (0:ℝ) 1) : 0 < f t := by
  by_contra! h
  obtain ⟨s,hs,eq⟩ := intermediate_value_Icc' ht.1 hc.continuousOn
    (show (0:ℝ) ∈ Icc (f t) (f 0) from ⟨h,h0.le⟩)
  exact hn s ⟨hs.1,hs.2.trans ht.2⟩ eq

theorem hermitian_path (a b x y : ℝ → ℝ) (ca : Continuous a)
    (cd : Continuous (fun t => detH (a t) (b t) (x t) (y t)))
    (pa : 0 < a 0) (pd : 0 < detH (a 0) (b 0) (x 0) (y 0))
    (nz : ∀ t ∈ Icc (0:ℝ) 1, detH (a t) (b t) (x t) (y t) ≠ 0)
    (t : ℝ) (ht : t ∈ Icc (0:ℝ) 1) (r s v w : ℝ)
    (ne : (r ≠ 0 ∨ s ≠ 0) ∨ (v ≠ 0 ∨ w ≠ 0)) :
    0 < formH (a t) (b t) (x t) (y t) r s v w := by
  have h := signature_continuity cd pd nz
  have g : ∀ z ∈ Icc (0:ℝ) 1, a z ≠ 0 :=
    fun z hz => positive_pivot _ _ _ _ (h z hz)
  exact sylvester _ _ _ _ _ _ _ _ (signature_continuity ca pa g t ht) (h t ht) ne

theorem indefinite_nonzero : detH 1 (-1) 0 0 ≠ 0 ∧ formH 1 (-1) 0 0 1 0 1 0 = 0 := by
  norm_num [detH,formH]

theorem degeneracy (k d : ℝ) (h : d*k=1) : 1-d^2*k^2=0 := by
  rw [← mul_pow,h]; norm_num

theorem indefinite_cancellation (x : ℝ) : x^2 + (-1)*x^2 = 0 := by ring

theorem no_cancel (a b c e : ℝ) (h : a^2 + b^2 + c^2 + e^2 = 0) :
    a=0 ∧ b=0 ∧ c=0 ∧ e=0 := by
  refine ⟨?_,?_,?_,?_⟩ <;> nlinarith [sq_nonneg a,sq_nonneg b,sq_nonneg c,sq_nonneg e]

theorem trace_square_no_jet (a b c e A B C E K : ℝ)
    (h : ∀ t : ℝ, (a*t+A)^2+(b*t+B)^2+2*((c*t+C)^2+(e*t+E)^2)=K) :
    a=0 ∧ b=0 ∧ c=0 ∧ e=0 := by
  have q : a^2+b^2+2*(c^2+e^2)=0 := by
    linear_combination (h 1)/2+(h (-1))/2-h 0
  refine ⟨?_,?_,?_,?_⟩ <;> nlinarith [sq_nonneg a,sq_nonneg b,sq_nonneg c,sq_nonneg e]

theorem hermitian_trace (a b x y : ℝ) :
    a^2+b^2+2*(x^2+y^2) = (a+b)^2-2*detH a b x y := by unfold detH; ring

theorem trace_free (a b x y : ℝ) (h : a+b=0) :
    a^2+b^2+2*(x^2+y^2) = -2*detH a b x y := by
  rw [hermitian_trace,h]; ring

theorem jet_difference (a b y : ℝ) :
    (a*y+b)^2+(a*(-y)+b)^2-2*b^2 = 2*a^2*y^2 := by ring

end Energy

section Lattices

theorem uniform_orbit (k b d : ℤ) (h : d ≤ k+b) : d-k ≤ b := by omega

theorem dual_preserved (j x y : ℤ) (h : j ≤ max x y) (hx : x ≤ -1) (hy : y ≤ 0) :
    j-1 ≤ -1 := by omega

theorem shrink_integral (j s : ℤ) (h : j ≤ 2*s-1) : j-s-s ≤ -1 := by omega

theorem maximal_lattice (r : ℤ) (h : 2 ≤ r) : (r-1) - 2*(r-1) ≤ -1 := by omega

theorem cross_integrality (r : ℤ) (h : 1 ≤ r) : -1-(r-1) ≤ -1 := by omega

theorem strict_enlargement (r l : ℤ) (h : l=r) : 0 < l-(r-1) := by omega

theorem two_steps (r : ℤ) (mx : ∀ s : ℤ, 0 ≤ s → r-1-2*s ≤ -1 → r ≤ s) :
    r ≤ 1 := by
  by_contra! h
  have := mx (r-1) (by omega) (maximal_lattice r h)
  omega

theorem chain_pairing (i j : ℤ) :
    i/2+j/2-1+(if i%2=1 ∧ j%2=1 then 1 else 0) = (i+j)/2-1 := by
  split_ifs <;> omega

theorem dual_index (n : ℤ) : 1-(1-n)=n := by omega

theorem graded_annihilator (n : ℤ) : 1-n+2*(n-1)=n-1 := by omega

theorem parity_block (r s : ℤ) : (2*r+(2*s+1))/2-1=r+s-1 := by omega

theorem no_mixed_top (r s : ℤ) : 2*(r+s-1)<2*r+(2*s+1)-2 := by omega

theorem det_order_four (s t e o : ℤ) (h : e+o=4) (q : s=2*t+o) : 2*t-e=s-4 := by omega

theorem sum_levels (s d : ℤ) (h : d=s-4) (u : d=0) : s=4 := by omega

theorem reduction_step (x y r : ℤ) (h : x=y+2*r) (le : y≤x) : 0≤r := by omega

theorem smaller_basis (s n p : ℤ) (cancel : p<n) : s-n+p<s := by omega

theorem pairing_energy (n : ℤ) : (n+(n+2))/2-1=n := by omega

theorem cross_subleading (a b : ℤ) : a+b < max (2*a) (2*b+2) := by omega

theorem energy_tie (a b : ℤ) : 2*a=2*b+2 ↔ a=b+1 := by omega

def slots (n k : ℤ) : ℕ := ((k-n)/2+1).toNat

theorem slots_live (n k : ℤ) : 0 < slots n k ↔ n ≤ k := by unfold slots; omega

theorem slots_step (n k : ℤ) (h : n≤k+2) : slots n (k+2)=slots n k+1 := by unfold slots; omega

theorem low_dim (k : ℤ) (h : 0≤k) (u : k≤1) :
    2*slots 0 k+2*slots 2 k=2 := by unfold slots; omega

theorem second_dim : 2*slots 0 2+2*slots 2 2=6 := by decide

theorem three_low (a b c : ℤ) (ha : a≤1) (hb : b≤1) (hc : c≤1) :
    3≤slots a 1+slots b 1+slots c 1 := by unfold slots; omega

theorem order_types (a b c d : ℤ) (ab : a≤b) (bc : b≤c) (cd : c≤d)
    (s : a+b+c+d=4) (lo : 0≤a) (hi : 2≤c) :
    a=0 ∧ b=0 ∧ c=2 ∧ d=2 := by omega

theorem energy_rigidity (a b c d : ℤ) (ab : a≤b) (bc : b≤c) (cd : c≤d)
    (s : a+b+c+d=4)
    (bound : ∀ k : ℤ, slots a k+slots b k+slots c k+slots d k ≤ 2*slots 0 k+2*slots 2 k) :
    a=0 ∧ b=0 ∧ c=2 ∧ d=2 := by
  have h := bound (-1)
  have g := bound 1
  unfold slots at h g
  apply order_types a b c d ab bc cd s <;> omega

theorem conf_position (d : ℤ) (h : 2*d≤2) : d≤1 := by omega
theorem conf_velocity (d : ℤ) (h : 2*d+2≤2) : d≤0 := by omega
theorem acc_position (d : ℤ) (h : 2*d≤4) : d≤2 := by omega
theorem acc_velocity (d : ℤ) (h : 2*d+2≤4) : d≤1 := by omega

theorem right_order (n : ℤ) : (2*n-1)%2=1 := by omega

theorem leading_norm (n l : ℤ) (h : l=n-1) : n+l=2*n-1 := by omega

theorem small_error_sign (b t : ℝ) (ht : |t|<b) : 0<b+t := by
  have := (abs_lt.mp ht).1
  linarith

end Lattices

section Frames
theorem degree_zero_even (p m : ℝ) : (-p)/(-m)=p/m := by simp

theorem degree_zero_scale (p m t : ℝ) (ht : t≠0) : t*p/(t*m)=p/m := by
  exact mul_div_mul_left p m ht

theorem quarter_turn_odd (p : ℝ) (h : -p=p) : p=0 := by linarith

theorem degree_zero_obstruction : ∃ p m : ℝ, m≠0 ∧ p/m≠0 ∧ (-p)/(-m)=p/m :=
  ⟨2,3,by norm_num,by norm_num,degree_zero_even _ _⟩

theorem norm_det (x : ℝ) : (1+x)*(1-x+x^2)-x^3=1 := by ring

theorem norm_minor (x : ℝ) (h : 0≤x) : 0<1+x := by linarith

theorem norm_trailing (x : ℝ) : 3/4≤1-x+x^2 := by nlinarith [sq_nonneg (x-1/2)]

theorem norm_gram (x y : ℝ) (h : y=x) : (1-x)^2+y=1-x+x^2 := by rw [h];ring

theorem norm_off (x t : ℝ) : -t*(1-x)+t=t*x := by ring

theorem frame_det (x : ℝ) : -x-(1-x)=-1 := by ring

noncomputable def phaseReal (x y : ℝ) := (x^3-3*x*y^2)/(x^2+y^2)

theorem non_additive : phaseReal 1 0 + phaseReal 0 1 ≠ phaseReal (1+0) (0+1) := by
  norm_num [phaseReal]

theorem bounded_power (a C : ℝ) (h : ∀ t : ℝ, |a*t|≤C) : a=0 := by
  by_contra ne
  have hx := h ((C+1)/a)
  rw [mul_div_cancel₀ _ ne] at hx
  linarith [le_abs_self (C+1)]

theorem boost_bound (b c j : ℤ) (h : c=b+j) (w : b≤j) : 2*b≤c := by omega

theorem boost_saturation (b c j : ℤ) (h : c=b+j) (w : 2*b=c) : b=j := by omega

theorem frame_growth (o : ℕ → ℕ) (base : o 0=0)
    (rec : ∀ j, 0<j → ∃ i, 0 < i ∧ i≤j ∧ o j≤1+o (j-i)) (j : ℕ) : o j≤j := by
  induction j using Nat.strongRecOn with
  | ind j ih =>
    by_cases h : j=0
    · simp [h,base]
    · obtain ⟨i,hi,hu,ho⟩ := rec j (by omega)
      have := ih (j-i) (by omega)
      omega

theorem product_growth (i j a b : ℕ) (u : a ≤ i) (v : b≤j) : a+b ≤ i+j := by omega

theorem convolution_growth (i j k v : ℕ) (h : 0 < i) (s : i+j=k) (t : v≤j) :
    1+v≤k := by omega

theorem amplitude_bound (d m : ℕ) (h : d-1≤m) : d≤m+1 := by omega

theorem plane_wave_bound (o : ℕ → ℕ) (base : o 0=0)
    (rec : ∀ j, 0<j → ∃ i, 0 < i ∧ i≤j ∧ o j≤1+o (j-i))
    (d m : ℕ) (onshell : d-1≤o m) : d≤m+1 :=
  amplitude_bound d m (onshell.trans (frame_growth o base rec m))

theorem flat_comparison (n c m d : ℕ) (h : c+m+2=n) (v : d≤m+1) : d+c≤n-1 := by omega

theorem forbidden (m d : ℕ) : (¬d≤m+1) ↔ m+2≤d := by omega

theorem pure_weyl_excluded (p q m : ℕ) (hn : 2*p+3*q≤7) (hm : m+2=p+2*q) :
    ¬4≤m+1 := by omega

theorem pure_weyl_wall (p q : ℕ) (h : 2*p+3*q=8) : (p=4 ∧ q=0) ∨ (p=1 ∧ q=2) := by omega

theorem pure_cut (p q m : ℕ) (h : m+2=p+2*q) : (4>m+1 ↔ p+2*q≤4) := by omega

theorem pure_escape (p q m : ℕ) (h : m+2=p+2*q) (w : 2*p+3*q=8)
    (pass : 4≤m+1) : p=1 ∧ q=2 ∧ m=3 := by omega

theorem c7_leading (b c e : ℝ) : (b*e-c^2)+2*e*b=3*b*e-c^2 := by ring

theorem c7_nonvanishing : ∃ b c e : ℝ, 3*b*e-c^2≠0 := ⟨0,1,0,by norm_num⟩

theorem c7_missing_pair (n c m : ℕ) (h : n=7) (s : c+m+2=n) (u : c≥3) :
    4>m+1 := by omega

end Frames

section Tables
-- Rows list both chiralities, indexed by the number of barred factors.
def w8 : List (List ℕ) := [[1,0,1,0,1]]
def w10 : List (List ℕ) := [[1,0,1,0,1],[1,0,1,1,0,1]]
def w12 : List (List ℕ) := [[2,1,2,1,2],[1,0,1,1,0,1],[2,0,1,1,1,0,2]]
def w14 : List (List ℕ) := [[1,0,2,0,1],[3,2,6,6,2,3],[2,0,3,1,3,0,2],[1,0,1,1,1,1,0,1]]
def w16 : List (List ℕ) := [[2,1,3,1,2],[4,5,9,9,5,4],[7,6,18,14,18,6,7],
  [2,0,3,3,3,3,0,2],[2,0,2,1,1,1,2,0,2]]
def w18 : List (List ℕ) := [[2,1,3,1,2],[7,12,24,24,12,7],[15,18,48,45,48,18,15],
  [12,11,33,37,37,33,11,12],[3,0,5,3,6,3,5,0,3],[2,0,1,2,1,1,2,1,0,2]]
def dims (w : List (List ℕ)) := w.map List.sum
def total (w : List (List ℕ)) := (dims w).sum
def five (w : List (List ℕ)) := (dims w)[1]?.getD 0
def old14 : List (List ℕ) := [[1,0,2,0,1],[2,2,6,6,2,2],[0,0,3,1,3,0,0],[0,0,0,0,0,0,0,0]]
def vis16 : List (List ℕ) := [[2,1,3,1,2],[4,5,9,9,5,4],[7,6,18,14,18,6,7],
  [1,0,3,3,3,3,0,1],[1,0,1,0,1,0,1,0,1]]

theorem base_weights : [total w8,total w10,total w12]=[3,7,19] := by decide
theorem fourteen : dims w14=[4,22,11,6] ∧ total w14=43 := by decide
theorem sixteen : dims w16=[9,36,76,16,11] ∧ total w16=148 := by decide
theorem eighteen : dims w18=[9,86,207,186,28,12] ∧ total w18=528 := by decide

theorem through14 : ([w8,w10,w12,w14].map total).sum=72 := by decide
theorem previous14 : total old14=31 ∧ ([w8,w10,w12,old14].map total).sum=60 := by decide
theorem repaired12 : List.zipWith Nat.sub (dims w14) (dims old14)=[0,2,4,6] := by decide
theorem five_through16 : ([w10,w12,w14,w16].map five).sum=66 := by decide
theorem five_at18 : five w18=86 := by decide
theorem through16_proviso : ((dims vis16).take 4).sum=135 ∧ total vis16=140 := by decide
theorem remaining16 : List.zipWith Nat.sub (dims w16) (dims vis16)=[0,0,0,2,6] := by decide
theorem escaping8 : total w16-total vis16=8 := by decide

theorem pure_multiplicities : (4+1)*(0+1)+(1+1)*(2+1)=11 := by decide

theorem seven_generic :
    (238024885456800:ℤ)*(-26034048000000)-3330697050354240*0 =
    -6196751293176833126400000000 := by decide

theorem seven_kernel (x y : ℚ) : 0*x+7689500263710720*y=0 ↔ y=0 := by
  constructor <;> intro h <;> linarith

theorem seven_escape (x y : ℚ) (h : 0*x+7689500263710720*y=0) (nz : x≠0 ∨ y≠0) :
    238024885456800*x+3330697050354240*y≠0 := by
  have t := (seven_kernel x y).mp h
  have u := nz.resolve_right (not_not.mpr t)
  rw [t,mul_zero,add_zero]
  exact mul_ne_zero (by norm_num) u

end Tables
end Rigid

namespace Rigid
variable {R : Type*} [Ring R] [StarRing R]
theorem mutant1 (k b d : ℤ) (h : d ≤ k+b+1) : d-k ≤ b := by omega

theorem mutant2 (j x y : ℤ) (h : j ≤ max x y) (hx : x ≤ -1) (hy : y ≤ 1) :
    j-1 ≤ -1 := by omega

theorem mutant3 (j s : ℤ) (h : j ≤ 2*s) : j-s-s ≤ -1 := by omega

theorem mutant4 (r : ℤ) (h : 1 ≤ r) : (r-1) - 2*(r-1) ≤ -1 := by omega

theorem mutant5 (r : ℤ) (h : 0 ≤ r) : -1-(r-1) ≤ -1 := by omega

theorem mutant6 (i j : ℤ) :
    i/2+j/2-1+(if i%2=1 ∧ j%2=1 then 2 else 0) = (i+j)/2-1 := by
  split_ifs <;> omega

theorem mutant7 (r s : ℤ) : 2*(r+s-1)>2*r+(2*s+1)-2 := by omega

theorem mutant8 (s t e o : ℤ) (h : e+o=3) (q : s=2*t+o) : 2*t-e=s-4 := by omega

theorem mutant9 (s d : ℤ) (h : d=s-5) (u : d=0) : s=4 := by omega

theorem mutant10 (n : ℤ) : (n+(n+4))/2-1=n := by omega

theorem mutant11 (a b : ℤ) : a+b < max (2*a) (2*b) := by omega

theorem mutant12 (a b : ℤ) : 2*a=2*b+2 ↔ a=b+2 := by omega

theorem mutant13 (a b c : ℤ) (ha : a≤1) (hb : b≤1) (hc : c≤2) :
    3≤slots a 1+slots b 1+slots c 1 := by unfold slots; omega

theorem mutant14 (a b c d : ℤ) (ab : a≤b) (bc : b≤c) (cd : c≤d)
    (s : a+b+c+d=4) (lo : 0≤a) (hi : 1≤c) :
    a=0 ∧ b=0 ∧ c=2 ∧ d=2 := by omega

theorem mutant15 (a b c d : ℤ) (ab : a≤b) (bc : b≤c) (cd : c≤d)
    (s : a+b+c+d=5)
    (bound : ∀ k : ℤ, slots a k+slots b k+slots c k+slots d k ≤ 2*slots 0 k+2*slots 2 k) :
    a=0 ∧ b=0 ∧ c=2 ∧ d=2 := by
  have h := bound (-1)
  have g := bound 1
  unfold slots at h g
  apply order_types a b c d ab bc cd s <;> omega

theorem mutant16 (d : ℤ) (h : 2*d≤4) : d≤1 := by omega

theorem mutant17 (d : ℤ) (h : 2*d+2≤6) : d≤1 := by omega

theorem mutant18 (p m : ℝ) : (-p)/(-m)=-(p/m) := by simp

theorem mutant19 (x : ℝ) : (1+x)*(1-x+x^2)+x^3=1 := by ring

theorem mutant20 (x : ℝ) : 4/5≤1-x+x^2 := by nlinarith [sq_nonneg (x-1/2)]

theorem mutant21 (x y : ℝ) (h : y=x) : (1-x)^2-y=1-x+x^2 := by rw [h];ring

theorem mutant22 (x t : ℝ) : -t*(1-x)-t=t*x := by ring

theorem mutant23 (b c j : ℤ) (h : c=b+j) (w : b≤j+1) : 2*b≤c := by omega

theorem mutant24 (o : ℕ → ℕ) (base : o 0=0)
    (rec : ∀ j, 0<j → ∃ i, 0 < i ∧ i≤j ∧ o j≤2+o (j-i)) (j : ℕ) : o j≤j := by
  induction j using Nat.strongRecOn with
  | ind j ih =>
    by_cases h : j=0
    · simp [h,base]
    · obtain ⟨i,hi,hu,ho⟩ := rec j (by omega)
      have := ih (j-i) (by omega)
      omega

theorem mutant25 (i j a b : ℕ) (u : a ≤ i) (v : b≤j+1) : a+b ≤ i+j := by omega

theorem mutant26 (i j k v : ℕ) (h : 0 ≤ i) (s : i+j=k) (t : v≤j) :
    1+v≤k := by omega

theorem mutant27 (d m : ℕ) (h : d-2≤m) : d≤m+1 := by omega

theorem mutant28 (p q m : ℕ) (hn : 2*p+3*q≤8) (hm : m+2=p+2*q) :
    ¬4≤m+1 := by omega

theorem mutant29 (p q m : ℕ) (h : m+2=p+2*q) : (4>m+1 ↔ p+2*q≤5) := by omega

theorem mutant30 (b c e : ℝ) : (b*e-c^2)+2*e*b=2*b*e-c^2 := by ring

theorem mutant31 : ([w8,w10,w12,w14].map total).sum=71 := by decide

theorem mutant32 : ([w10,w12,w14,w16].map five).sum=64 := by decide

theorem mutant33 : five w18=85 := by decide

theorem mutant34 : total w16-total vis16=7 := by decide

theorem mutant35 (x y : ℚ) : 1*x+7689500263710720*y=0 ↔ y=0 := by
  constructor <;> intro h <;> linarith

theorem mutant36 (a b c e A B C E K : ℝ)
    (h : ∀ t : ℝ, (a*t+A)^2+(b*t+B)^2-2*((c*t+C)^2+(e*t+E)^2)=K) :
    a=0 ∧ b=0 ∧ c=0 ∧ e=0 := by
  have q : a^2+b^2+2*(c^2+e^2)=0 := by
    linear_combination (h 1)/2+(h (-1))/2-h 0
  refine ⟨?_,?_,?_,?_⟩ <;> nlinarith [sq_nonneg a,sq_nonneg b,sq_nonneg c,sq_nonneg e]

theorem mutant37 (p : R) :
    star (1-p*star p)*(1-p*star p)+star (star p)*star p =
      1+p*star p+(p*star p)^2 := by
  simp only [star_sub,star_mul,star_star,star_one];noncomm_ring

theorem mutant38 (p : R) :
    star (1-p*star p)*(-p)+star (star p)*1=-p*star p*p := by
  simp only [star_sub,star_mul,star_star,star_one];noncomm_ring

end Rigid
