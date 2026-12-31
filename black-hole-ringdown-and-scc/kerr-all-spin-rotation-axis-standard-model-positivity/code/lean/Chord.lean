import Mathlib
open Set
namespace Chord
set_option maxHeartbeats 1500000

noncomputable def moment (y m : ℝ) :=
  y^2/4 + ((y-m)*(y-3*m-2)+(y+m)*(y+3*m-2))/16

theorem expand (y m : ℝ) : moment y m = (3*y^2 + 3*m^2 - 2*y)/8 := by
  unfold moment
  ring

theorem reflect (y m : ℝ) : moment y (-m) = moment y m := by
  rw [expand, expand]
  ring

theorem sector (m : ℝ) : moment m m = m*(3*m-1)/4 := by
  rw [expand]
  ring

theorem upStep (j m : ℝ) : j*(j+1)-(m+1)^2-(m+1) = j*(j+1)-m^2-3*m-2 := by ring

theorem downStep (j m : ℝ) : j*(j+1)-(m-1)^2+(m-1) = j*(j+1)-m^2+3*m-2 := by ring

theorem ladder (y m b c : ℝ) (hb : b^2=(y-m)*(y-3*m-2))
    (hc : c^2=(y+m)*(y+3*m-2)) :
    (y/2)^2 + (b/4)^2 + (c/4)^2 = moment y m := by
  unfold moment
  linarith

theorem threeSquares (x y z a b c : ℝ) :
    (x*a+y*b+z*c)^2 ≤ (x^2+y^2+z^2)*(a^2+b^2+c^2) := by
  linarith only [sq_nonneg (x*b-y*a),sq_nonneg (x*c-z*a),sq_nonneg (y*c-z*b)]

theorem contraction (x y z a b c : ℝ) (h : x^2+y^2+z^2 ≤ 1) :
    |x*a+y*b+z*c| ≤ Real.sqrt (a^2+b^2+c^2) := by
  have t := (threeSquares x y z a b c).trans (mul_le_mul_of_nonneg_right h (by positivity))
  rw [one_mul] at t
  exact (Real.sqrt_sq_eq_abs _).symm.trans_le (Real.sqrt_le_sqrt t)

theorem rotation (x z w y m b c : ℝ) (h : x^2+z^2+w^2 ≤ 1)
    (hb : b^2=(y-m)*(y-3*m-2)) (hc : c^2=(y+m)*(y+3*m-2)) :
    |x*(y/2)+z*(b/4)+w*(c/4)| ≤ Real.sqrt (moment y m) := by
  rw [← ladder y m b c hb hc]
  exact contraction _ _ _ _ _ _ h

theorem weighted (d j u y m : ℝ) (h : |d| ≤ Real.sqrt (moment y m)) :
    |Real.sqrt (j+1/2)*u*d| ≤ Real.sqrt (j+1/2)*|u| *Real.sqrt (moment y m) := by
  rw [abs_mul,abs_mul,abs_of_nonneg (Real.sqrt_nonneg _)]
  exact mul_le_mul_of_nonneg_left h (by positivity)

theorem synthesis {n : ℕ} (u j d y : Fin n → ℝ) (m : ℝ)
    (h : ∀ i, |d i| ≤ Real.sqrt (moment (y i) m)) :
    |∑ i, Real.sqrt (j i+1/2)*u i*d i| ≤
      ∑ i, Real.sqrt (j i+1/2)*|u i| *Real.sqrt (moment (y i) m) := by
  apply (Finset.abs_sum_le_sum_abs _ _).trans
  exact Finset.sum_le_sum fun i _ => weighted _ _ _ _ _ (h i)

theorem quadratic (a b u : ℝ) :
    (1-u)*a^2 + u*b^2 - ((1-u)*a+u*b)^2 = u*(1-u)*(b-a)^2 := by ring

theorem peak (u : ℝ) : u*(1-u) ≤ 1/4 := by nlinarith [sq_nonneg (u-1/2)]

theorem correction (u M h : ℝ) (hm : 0 ≤ M) :
    M/2*(u*(1-u)*h^2) ≤ M*h^2/8 := by
  have a := mul_le_mul_of_nonneg_right (peak u) (show 0 ≤ M*h^2 by positivity)
  linarith

theorem bend {f g k : ℝ → ℝ} {a b M : ℝ}
    (d : ∀ x ∈ Icc a b, HasDerivAt f (g x) x)
    (e : ∀ x ∈ Icc a b, HasDerivAt g (k x) x)
    (h : ∀ x ∈ Icc a b, -M ≤ k x) :
    ConvexOn ℝ (Icc a b) (fun x => f x + M/2*x^2) := by
  have p : ∀ x ∈ Icc a b, HasDerivAt (fun z => f z + M/2*z^2) (g x+M*x) x := by
    intro x hx
    convert (d x hx).add (((hasDerivAt_id' x).pow 2).const_mul (M/2)) using 1
    norm_num
    ring
  refine convexOn_of_hasDerivWithinAt2_nonneg (convex_Icc a b)
    (f' := fun x => g x + M*x) (f'' := fun x => k x + M)
    (fun x hx => (p x hx).continuousAt.continuousWithinAt)
    (fun x hx => (p x (interior_subset hx)).hasDerivWithinAt) ?_ ?_
  · intro x hx
    have q := (e x (interior_subset hx)).add ((hasDerivAt_id' x).const_mul M)
    rw [mul_one] at q
    exact q.hasDerivWithinAt
  · intro x hx
    linarith [h x (interior_subset hx)]

theorem upper {f g k : ℝ → ℝ} {a b M u : ℝ}
    (ab : a ≤ b) (hu : u ∈ Icc (0:ℝ) 1) (hm : 0 ≤ M)
    (d : ∀ x ∈ Icc a b, HasDerivAt f (g x) x)
    (e : ∀ x ∈ Icc a b, HasDerivAt g (k x) x)
    (h : ∀ x ∈ Icc a b, -M ≤ k x) :
    f ((1-u)*a+u*b) - ((1-u)*f a+u*f b) ≤ M*(b-a)^2/8 := by
  have r := (bend d e h).2 (left_mem_Icc.mpr ab) (right_mem_Icc.mpr ab)
    (sub_nonneg.mpr hu.2) hu.1 (sub_add_cancel 1 u)
  simp only [smul_eq_mul] at r
  linarith only [r,congrArg (fun x : ℝ => M/2*x) (quadratic a b u),correction u M (b-a) hm]

theorem interpolation {f g k : ℝ → ℝ} {a b M u : ℝ}
    (ab : a ≤ b) (hu : u ∈ Icc (0:ℝ) 1) (hm : 0 ≤ M)
    (d : ∀ x ∈ Icc a b, HasDerivAt f (g x) x)
    (e : ∀ x ∈ Icc a b, HasDerivAt g (k x) x)
    (h : ∀ x ∈ Icc a b, |k x| ≤ M) :
    |f ((1-u)*a+u*b) - ((1-u)*f a+u*f b)| ≤ M*(b-a)^2/8 := by
  refine abs_le.mpr ⟨?_,upper ab hu hm d e (fun x hx => (abs_le.mp (h x hx)).1)⟩
  have r := upper (f := fun z => -f z) (g := fun z => -g z) (k := fun z => -k z)
    ab hu hm (fun x hx => (d x hx).neg) (fun x hx => (e x hx).neg)
    (fun x hx => neg_le_neg (abs_le.mp (h x hx)).2)
  linarith

theorem parameter {a b x : ℝ} (ab : a < b) (hx : x ∈ Icc a b) :
    ∃ u ∈ Icc (0:ℝ) 1, (1-u)*a+u*b=x := by
  have t := sub_pos.mpr ab
  refine ⟨(x-a)/(b-a), ⟨div_nonneg (sub_nonneg.mpr hx.1) t.le, (div_le_one t).mpr (by linarith [hx.2])⟩, ?_⟩
  field_simp
  ring

theorem endpoints {p q u H : ℝ} (hu : u ∈ Icc (0:ℝ) 1)
    (hp : |p| ≤ H) (hq : |q| ≤ H) : |(1-u)*p+u*q| ≤ H := by
  apply (abs_add_le _ _).trans
  rw [abs_mul,abs_mul,abs_of_nonneg (sub_nonneg.mpr hu.2),abs_of_nonneg hu.1]
  linarith [mul_le_mul_of_nonneg_left hp (sub_nonneg.mpr hu.2),mul_le_mul_of_nonneg_left hq hu.1]

theorem amplitude {f g k : ℝ → ℝ} {a b M x H : ℝ}
    (ab : a < b) (hx : x ∈ Icc a b) (hm : 0 ≤ M)
    (d : ∀ z ∈ Icc a b, HasDerivAt f (g z) z)
    (e : ∀ z ∈ Icc a b, HasDerivAt g (k z) z)
    (h : ∀ z ∈ Icc a b, |k z| ≤ M) (p : |f a| ≤ H) (q : |f b| ≤ H) :
    |f x| ≤ H + M*(b-a)^2/8 := by
  obtain ⟨u,hu,rfl⟩ := parameter ab hx
  have v := interpolation ab.le hu hm d e h
  linarith [abs_sub_abs_le_abs_sub (f ((1-u)*a+u*b)) ((1-u)*f a+u*f b),endpoints hu p q]

theorem tube {x v H E : ℝ} (a : |x-v| ≤ E) (b : |v| ≤ H) : |x| ≤ H+E := by
  linarith [abs_sub_abs_le_abs_sub x v]

theorem square {x H : ℝ} (h : |x| ≤ H) : x^2 ≤ H^2 := by
  simpa using pow_le_pow_left₀ (abs_nonneg x) h 2

theorem helicities {x y A B e : ℝ} (h : |x| ≤ A+e) (k : |y| ≤ B+e) :
    x^2+y^2 ≤ (A+e)^2+(B+e)^2 := add_le_add (square h) (square k)

theorem fineStep (i : ℕ) :
    ((i:ℝ)+1)*Real.pi/2048 - i*Real.pi/2048 = Real.pi/2048 := by ring

theorem splitFour (j : ℕ) : ((4:ℝ)*j+4)*Real.pi/2048 = ((j:ℝ)+1)*Real.pi/512 := by ring

theorem refinement (M : ℝ) : M*(Real.pi/2048)^2/8 = (M*(Real.pi/512)^2/8)/16 := by ring

theorem parameterError (M : ℝ) : M*(2/48)^2/8 = M/(2*48^2) := by ring
end Chord
#print axioms Chord.interpolation
#print axioms Chord.amplitude
#print axioms Chord.synthesis
