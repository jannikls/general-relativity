import KdsAll.RightBentPhase
import KdsAll.Riccati

/-! The event current of §3. B denotes the additive constant nL+Z+1 in V.
We cancel s in the multiplier to keep a regular value at the seam. -/
noncomputable section
namespace KdsAll.Left
open KdsAll.Right
set_option maxHeartbeats 2000000

def P2 (Z y : ℝ) := 2*(Z-y)-2*(2*y-1)
def H1 (o Z y : ℝ) := P1 Z y + (o-y)*P2 Z y
def V1 (U y : ℝ) := -U/y^2-3

def weight (h s v : ℝ) := 5*h*s*v / (6*h+5*s^2*v)

def slope (h h' s v v' : ℝ) :=
  (25*s^2*v^2*(s*h'+h)+30*h^2*(s*v'-v))/(6*h+5*s^2*v)^2

def b (o Z U B y : ℝ) := weight (H o Z y) (o-y) (V U B y)
def b1 (o Z U B y : ℝ) := slope (H o Z y) (H1 o Z y) (o-y) (V U B y) (V1 U y)
def six (p s v v' w w' : ℝ) := 2*s*v*w-w^2+2*p*s*v'-p*w'

variable {o Z U B Q y : ℝ}

theorem rational (h s v : ℝ) (hs : 0 < s) :
    weight h s v = 5*(h/s)*(s*v)/(6*(h/s)+5*(s*v)) := by
  unfold weight
  rw [show 6*(h/s)+5*(s*v) = (6*h+5*s^2*v)/s by field_simp]
  rw [div_div_eq_mul_div]
  congr 1
  field_simp

theorem h_positive (hy : 1 ≤ y) (hs : y ≤ o) (hc : o < Z) (ho : 1 < o) :
    0 < H o Z y := by
  have hh : H o Z y =
      y*(y-1)*(2*(Z-o)+(o-y)) + (o-y)*(2*y-1)*(Z-y) := by
    unfold H P P1
    ring
  rw [hh]
  have hy0 : 0 < y := by linarith
  have h2 : 0 < 2*y-1 := by linarith
  have := sub_pos.mpr hc
  have := sub_pos.mpr (hs.trans_lt hc)
  rcases hy.eq_or_lt with h|h
  · subst y
    have := sub_pos.mpr ho
    simp only [sub_self, mul_zero, zero_mul, zero_add]
    positivity
  · have := sub_pos.mpr h
    have := sub_nonneg.mpr hs
    positivity

theorem v_positive (hy : 1 ≤ y) (hs : y ≤ o) (hc : o < Z) (hu : 0 ≤ U)
    (five : U/(2*o)+2*Z ≤ V U B o) : 0 < V U B y := by
  have hy0 : 0 < y := by linarith
  have ho : 0 < o := by linarith
  unfold V at *
  linarith [div_le_div_of_nonneg_left hu hy0 hs, show 0 ≤ U/(2*o) by positivity]

theorem weight_bounds {h s v : ℝ} (hh : 0 < h) (hs : 0 < s) (hv : 0 < v) :
    0 < weight h s v ∧ s * weight h s v < h := by
  unfold weight
  refine ⟨by positivity, ?_⟩
  rw [← mul_div_assoc, div_lt_iff₀ (by positivity)]
  nlinarith only [sq_pos_of_pos hh]


theorem P1_derivative (Z y : ℝ) : HasDerivAt (P1 Z) (P2 Z y) y := by
  have h := hasDerivAt_id' y
  convert ((((h.const_mul 2).sub_const 1).mul (h.const_sub Z)).sub
    (h.mul (h.sub_const 1))) using 1 <;> try rfl
  unfold P2
  ring

theorem H_derivative (o Z y : ℝ) : HasDerivAt (H o Z) (H1 o Z y) y := by
  convert ((P_derivative Z y).const_mul 2).sub
    (((hasDerivAt_id' y).sub_const o).mul (P1_derivative Z y)) using 1 <;> try rfl
  unfold H1
  ring

theorem V_derivative (hy : 0 < y) (U B : ℝ) : HasDerivAt (V U B) (V1 U y) y := by
  have h := hasDerivAt_id' y
  convert (((hasDerivAt_const y U).div h hy.ne').add_const B).sub (h.const_mul 3) using 1 <;> try rfl
  unfold V1
  ring

theorem b_derivative (hy : 1 < y) (hs : y < o) (hc : o < Z) (hu : 0 ≤ U)
    (five : U/(2*o)+2*Z ≤ V U B o) : HasDerivAt (b o Z U B) (b1 o Z U B y) y := by
  have hh := h_positive hy.le hs.le hc (hy.trans hs)
  have hv := v_positive hy.le hs.le hc hu five
  have h' := H_derivative o Z y
  have s' := (hasDerivAt_id' y).const_sub o
  have v' := V_derivative (show 0 < y by linarith) U B
  have hd : 6*H o Z y + 5*(o-y)^2*V U B y ≠ 0 := by positivity
  convert (((h'.const_mul 5).mul s').mul v').div
    ((h'.const_mul 6).add (((s'.pow 2).const_mul 5).mul v')) hd using 1 <;> try rfl
  simp only [b1, slope, Pi.add_apply, Pi.mul_apply, Pi.pow_apply]
  ring

theorem cleared (o p h h' s d n r : ℝ) (hd : 0 < d) (hh : 0 < h) (hn : 0 < n) :
    o*d^2*(6*h*d+5*s^2*n)^2 *
      six p s (n/d) (r/d^2) (weight h s (n/d)) (slope h h' s (n/d) (r/d^2)) =
      reduced o p h h' s d n r := by
  unfold six weight slope reduced
  field_simp
  ring

theorem substitution (o Z U B y : ℝ) (hy : 0 < y) (ho : 0 < o) :
    remainder (y-1) (o-y) (Z-o) U (V U B o-2*Z-U/(2*o)) =
      reduced o (P Z y) (H o Z y) (H1 o Z y) (o-y) (2*y*o)
        (V U B y*(2*y*o)) (V1 U y*(2*y*o)^2) := by
  dsimp only [remainder]
  congr 1 <;> (try simp only [H, H1, P, P1, P2, V, V1]) <;> field_simp <;> ring

/-- Exact Eq. (6) on the open event side. -/
theorem six_nonneg (hy : 1 < y) (hs : y < o) (hc : o < Z) (hu : 0 ≤ U)
    (five : U/(2*o)+2*Z ≤ V U B o) :
    0 ≤ six (P Z y) (o-y) (V U B y) (V1 U y) (b o Z U B y) (b1 o Z U B y) := by
  have hh := h_positive hy.le hs.le hc (hy.trans hs)
  have hv := v_positive hy.le hs.le hc hu five
  have hy0 : 0 < y := by linarith
  have ho : 0 < o := hy0.trans hs
  have hd : 0 < 2*y*o := by positivity
  have he : 0 ≤ V U B o-2*Z-U/(2*o) := by linarith
  have h := table_nonneg (sub_nonneg.mpr hy.le) (sub_nonneg.mpr hs.le) (sub_nonneg.mpr hc.le) hu he
  rw [← expansion, substitution _ _ _ _ _ hy0 ho, ← cleared _ _ _ _ _ _ _ _ hd hh (mul_pos hv hd),
    mul_div_cancel_right₀ _ hd.ne', mul_div_cancel_right₀ _ (pow_ne_zero 2 hd.ne')] at h
  exact nonneg_of_mul_nonneg_right h (by positivity)

theorem left_bulk {p p' f f' f'' s v v' w w' nd n : ℝ}
    (hp : 0 < p) (hf : 0 < f) (hQ : 0 < Q) (hd : 0 ≤ nd) (hn : 0 ≤ n)
    (h1 : p*f' = w*f) (h2 : p'*f'+p*f'' = w'*f+w*f')
    (hw : s*w < 2*p+s*p') (h6 : 0 ≤ six p s v v' w w') :
    bulk p p' f f' f'' (Q*(-s)) Q 0 0 v v' nd n ≤ 0 := by
  have hkin : p'*f*(Q*(-s))-p*f'*(Q*(-s))-2*p*f*Q = -(Q*f*(2*p+s*p'-s*w)) := by
    linear_combination Q*s*h1
  have hpot : 2*p*((Q*(-s))*(f'*v+f*v')+
      (p'*(f'*Q+f*0)+p*(f''*Q+2*f'*0+f*0))/2) = -(Q*f*six p s v v' w w') := by
    unfold six
    linear_combination Q*(w-2*s*v)*h1+Q*p*h2
  unfold bulk
  apply add_nonpos
  · rw [hkin]
    exact mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr
      (mul_nonneg (mul_pos hQ hf).le (sub_nonneg.mpr hw.le))) hd
  · apply mul_nonpos_of_nonpos_of_nonneg _ hn
    apply nonpos_of_mul_nonpos_right _ (show 0 < 2*p by positivity)
    rw [hpot]
    exact neg_nonpos.mpr (by positivity)

theorem event_weight (ho : 1 < o) (hc : o < Z) (hu : 0 ≤ U)
    (five : U/(2*o)+2*Z ≤ V U B o) :
    0 < b o Z U B 1 ∧ b o Z U B 1 < Z-1 := by
  have h := weight_bounds (h_positive le_rfl ho.le hc ho) (sub_pos.mpr ho)
    (v_positive le_rfl ho.le hc hu five)
  refine ⟨h.1, (mul_lt_mul_iff_right₀ (sub_pos.mpr ho)).mp ?_⟩
  rw [show (o-1)*(Z-1) = H o Z 1 by unfold H P P1; ring]
  exact h.2

def J (o Z U B Q : ℝ) (f a i c j : ℝ → ℝ) (t : ℝ) :=
  -(P Z t*f t*(Q*(t-o)))*((c t)^2+(j t)^2) - P Z t*f t*Q*(a t*c t+i t*j t) +
    (V U B t*f t*(Q*(t-o))+b o Z U B t*f t*Q/2)*((a t)^2+(i t)^2)

def SolvesAt (o Z U B Q : ℝ) (a i c j : ℝ → ℝ) (t : ℝ) : Prop :=
  HasDerivAt a (c t) t ∧ HasDerivAt i (j t) t ∧ ∃ X Y : ℝ,
    HasDerivAt c X t ∧ HasDerivAt j Y t ∧
    P Z t*X + P1 Z t*c t = V U B t*a t - (2*(Q*(t-o))*j t + Q*i t) ∧
    P Z t*Y + P1 Z t*j t = V U B t*i t + (2*(Q*(t-o))*c t + Q*a t)

variable {a i c j f : ℝ → ℝ}

def IntegratingFactor (o Z U B : ℝ) (f : ℝ → ℝ) : Prop :=
  f 1 = 0 ∧ f o = 1 ∧ ∀ t ∈ Set.Ioo 1 o, 0 < f t ∧
    HasDerivAt f (b o Z U B t*f t/P Z t) t


theorem derivative_nonpos (hy : 1 < y) (hs : y < o) (hc : o < Z) (hu : 0 ≤ U)
    (five : U/(2*o)+2*Z ≤ V U B o) (hq : 0 < Q)
    (hf : IntegratingFactor o Z U B f) (hsol : SolvesAt o Z U B Q a i c j y) :
    DifferentiableAt ℝ (J o Z U B Q f a i c j) y ∧
      deriv (J o Z U B Q f a i c j) y ≤ 0 := by
  let f1 := fun t => b o Z U B t*f t/P Z t
  have hp (t : ℝ) (ht : t ∈ Set.Ioo 1 o) : 0 < P Z t := by
    have := sub_pos.mpr ht.1
    have := sub_pos.mpr (ht.2.trans hc)
    have : 0 < t := by linarith [ht.1]
    unfold P
    positivity
  have hpy := hp y ⟨hy,hs⟩
  have bf := b_derivative hy hs hc hu five
  obtain ⟨hf0,hf'⟩ := hf.2.2 y ⟨hy,hs⟩
  have hf1 : HasDerivAt f1 (deriv f1 y) y :=
    (((bf.mul hf').div (P_derivative Z y) hpy.ne').differentiableAt).hasDerivAt
  have pe : (fun t => P Z t*f1 t) =ᶠ[nhds y] (fun t => b o Z U B t*f t) := by
    filter_upwards [Ioo_mem_nhds hy hs] with t ht
    exact mul_div_cancel₀ _ (hp t ht).ne'
  have pe' := ((P_derivative Z y).mul hf1).unique ((bf.mul hf').congr_of_eventuallyEq pe)
  obtain ⟨ha,hi,X,Y,hc',hj,hx,hy'⟩ := hsol
  have hq' : HasDerivAt (fun t => Q*(t-o)) Q y := by
    simpa using (((hasDerivAt_id' y).sub_const o).const_mul Q)
  have hcder := current_derivative (σ := -1) (f1 := f1) (q1 := fun _ => Q) (q2 := fun _ => 0)
    (P_derivative Z y) hf' hf1 hq' (hasDerivAt_const y Q) (hasDerivAt_const y 0)
    (V_derivative (by linarith : 0 < y) U B) ha hi hc' hj
    (by simpa only [neg_one_mul, sub_eq_add_neg] using hx)
    (by simpa only [neg_one_mul, sub_neg_eq_add] using hy')
  have hjder : HasDerivAt (J o Z U B Q f a i c j) _ y :=
    hcder.congr_of_eventuallyEq (by
      filter_upwards [pe] with t ht
      unfold J current
      rw [← ht]
      ring)
  refine ⟨hjder.differentiableAt, ?_⟩
  rw [hjder.deriv, show y-o = -(o-y) by ring]
  have hw := (weight_bounds (h_positive hy.le hs.le hc (hy.trans hs)) (sub_pos.mpr hs)
    (v_positive hy.le hs.le hc hu five)).2
  apply left_bulk hpy hf0 hq (by positivity) (by positivity) pe.eq_of_nhds pe' _ (six_nonneg hy hs hc hu five)
  rw [show 2*P Z y+(o-y)*P1 Z y = H o Z y by unfold H; ring]
  exact hw

theorem matching (ho : 1 < o) (hc : o < Z) (hu : 0 ≤ U)
    (five : U/(2*o)+2*Z ≤ V U B o) (hq : 0 < Q)
    (hf : IntegratingFactor o Z U B f)
    (hsol : ∀ t ∈ Set.Ioo 1 o, SolvesAt o Z U B Q a i c j t)
    (hcont : ContinuousOn (J o Z U B Q f a i c j) (Set.Icc 1 o)) :
    0 ≤ a o*c o+i o*j o := by
  have anti : AntitoneOn (J o Z U B Q f a i c j) (Set.Icc 1 o) := by
    apply antitoneOn_of_deriv_nonpos (convex_Icc 1 o) hcont
    · rw [interior_Icc]
      intro t ht
      exact (derivative_nonpos ht.1 ht.2 hc hu five hq hf (hsol t ht)).1.differentiableWithinAt
    · rw [interior_Icc]
      intro t ht
      exact (derivative_nonpos ht.1 ht.2 hc hu five hq hf (hsol t ht)).2
  have hj := anti (Set.left_mem_Icc.mpr ho.le) (Set.right_mem_Icc.mpr ho.le) ho.le
  have h0 : b o Z U B o = 0 := by simp [b,weight]
  have hpo : 0 < P Z o := by
    have := sub_pos.mpr ho
    have := sub_pos.mpr hc
    have : 0 < o := by linarith
    unfold P
    positivity
  simp only [J, hf.1, hf.2.1, h0, sub_self, mul_zero, zero_mul, mul_one, zero_div,
    neg_zero, add_zero, zero_sub, neg_nonpos] at hj
  exact nonneg_of_mul_nonneg_right hj (mul_pos hpo hq)

end KdsAll.Left
