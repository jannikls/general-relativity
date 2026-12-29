import Mathlib.Analysis.Calculus.Deriv.MeanValue
import Mathlib.Analysis.Calculus.Deriv.Inv
import Mathlib.Analysis.Calculus.Deriv.Pow
import Mathlib.Tactic.LinearCombination
import Mathlib.Tactic.GCongr
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp

/-! Two-sided current identity and right comparison, Section IV.
The two real components of w are a,b. The components of its derivative are c,d.
The ODE is imposed at the evaluation point and no division by P is needed. -/
noncomputable section
namespace KdsAll.Right

set_option maxHeartbeats 1500000

def current (p f q q1 V f1 q2 a b c d : ℝ) : ℝ :=
  -(p*f*q)*(c^2+d^2) - p*f*q1*(a*c+b*d) +
    (V*f*q + p*(f1*q1+f*q2)/2)*(a^2+b^2)

def bulk (p p1 f f1 f2 q q1 q2 q3 V V1 normD norm : ℝ) : ℝ :=
  (p1*f*q-p*f1*q-2*p*f*q1)*normD +
    (q*(f1*V+f*V1)+(p1*(f1*q1+f*q2)+p*(f2*q1+2*f1*q2+f*q3))/2)*norm

/-- (4), for both choices of sign in the phase. -/
theorem current_derivative {p f f1 q q1 q2 V a b c d : ℝ → ℝ}
    {y p1 f2 q3 V1 X Y σ : ℝ}
    (hp : HasDerivAt p p1 y) (hf : HasDerivAt f (f1 y) y) (hf1 : HasDerivAt f1 f2 y)
    (hq : HasDerivAt q (q1 y) y) (hq1 : HasDerivAt q1 (q2 y) y)
    (hq2 : HasDerivAt q2 q3 y) (hV : HasDerivAt V V1 y)
    (ha : HasDerivAt a (c y) y) (hb : HasDerivAt b (d y) y)
    (hc : HasDerivAt c X y) (hd : HasDerivAt d Y y)
    (hx : p y*X + p1*c y = V y*a y + σ*(2*q y*d y + q1 y*b y))
    (hy : p y*Y + p1*d y = V y*b y - σ*(2*q y*c y + q1 y*a y)) :
    HasDerivAt (fun t => current (p t) (f t) (q t) (q1 t) (V t) (f1 t) (q2 t)
      (a t) (b t) (c t) (d t))
      (bulk (p y) p1 (f y) (f1 y) f2 (q y) (q1 y) (q2 y) q3 (V y) V1
       ((c y)^2+(d y)^2) ((a y)^2+(b y)^2)) y := by
  have hn := (ha.pow 2).add (hb.pow 2)
  have hn1 := (hc.pow 2).add (hd.pow 2)
  have hs := (ha.mul hc).add (hb.mul hd)
  have h := ((((hp.mul hf).mul hq).neg.mul hn1).sub
    (((hp.mul hf).mul hq1).mul hs)).add
    ((((hV.mul hf).mul hq).add ((hp.mul ((hf1.mul hq1).add (hf.mul hq2))).div_const 2)).mul hn)
  convert h using 1 <;> try rfl
  simp only [bulk, Pi.mul_apply, Pi.neg_apply, Pi.add_apply, Pi.pow_apply]
  linear_combination f y*(2*q y*c y+q1 y*a y)*hx + f y*(2*q y*d y+q1 y*b y)*hy

def P (Z y : ℝ) : ℝ := y*(y-1)*(Z-y)
def P1 (Z y : ℝ) : ℝ := (2*y-1)*(Z-y)-y*(y-1)
def V (U B y : ℝ) : ℝ := U/y+B-3*y
def qStar (o Z Q k y : ℝ) : ℝ := Q*(y-o)*(1+k*(Z-y))
def q1Star (o Z Q k y : ℝ) : ℝ := Q*(1+k*(Z-y)-k*(y-o))
def VStar (o Z U B Q k y : ℝ) : ℝ :=
  V U B y + Q^2*(y-o)^2*k*(2+k*(Z-y))/(y*(y-1))
def g0 (o Z y : ℝ) : ℝ := (y-o)*(2+4*(o-1)+(y-o)-5*(Z-y)) - P1 Z o
def R (o Z k y : ℝ) : ℝ :=
  k*(y-o)*((2*(o-1)*y+(y-o))*(2+k*(Z-y))-k*(y-o)*y*(y-1))
def V1Star (o Z U Q k y : ℝ) : ℝ :=
  (-U + Q^2*R o Z k y/(y-1)^2)/y^2 - 3

variable {o Z U B Q k y ϖ A : ℝ}

theorem potential_shift (ho : 1 < o) (hl : o < y) (hw : y < Z) :
    VStar o Z U B Q k y = V U B y + ((qStar o Z Q k y)^2 - (Q*(y-o))^2) / P Z y := by
  have hy : 0 < y := by linarith
  have hy' : 0 < y-1 := by linarith
  have hw' := sub_pos.mpr hw
  unfold VStar qStar P
  field_simp
  ring

theorem P_derivative (Z y : ℝ) : HasDerivAt (P Z) (P1 Z y) y := by
  have h := hasDerivAt_id' y
  convert (h.mul (h.sub_const 1)).mul (h.const_sub Z) using 1 <;> try rfl
  simp only [P1, Pi.mul_apply]
  ring

theorem qStar_derivative (o Z Q k y : ℝ) :
    HasDerivAt (qStar o Z Q k) (q1Star o Z Q k y) y := by
  have h := hasDerivAt_id' y
  convert ((h.sub_const o).const_mul Q).mul (((h.const_sub Z).const_mul k).const_add 1) using 1 <;> try rfl
  unfold q1Star
  ring

theorem q1Star_derivative (o Z Q k y : ℝ) :
    HasDerivAt (q1Star o Z Q k) (-2*Q*k) y := by
  have h := hasDerivAt_id' y
  convert ((((h.const_sub Z).const_mul k).const_add 1).sub
    ((h.sub_const o).const_mul k)).const_mul Q using 1 <;> try rfl
  ring

theorem VStar_derivative (hy : 1 < y) (o Z U B Q k : ℝ) :
    HasDerivAt (VStar o Z U B Q k) (V1Star o Z U Q k y) y := by
  have h := hasDerivAt_id' y
  have hy0 : 0 < y := by linarith
  have hy1 := sub_pos.mpr hy
  have hv := (((hasDerivAt_const y U).div h hy0.ne').add_const B).sub (h.const_mul 3)
  have ht := ((((h.sub_const o).pow 2).const_mul (Q^2)).mul_const k).mul
    (((h.const_sub Z).const_mul k).const_add 2)
  convert hv.add (ht.div (h.mul (h.sub_const 1)) (mul_pos hy0 hy1).ne') using 1 <;> try rfl
  simp only [V1Star, R, Pi.mul_apply, Pi.pow_apply]
  field_simp
  ring

def H (o Z y : ℝ) : ℝ := 2*P Z y - (y-o)*P1 Z y

theorem H_factor (o Z y : ℝ) :
    H o Z y = (Z-y)*(2*(o-1)*y+(y-o)) + (y-o)*y*(y-1) := by
  unfold H P P1
  ring

theorem kinetic_bound (ho : 1 < o) (hl : o < y) (hw : y < Z) (hQ : 0 < Q)
    (hk : 0 ≤ k) (hv : k*(Z-o) < 1) :
    P1 Z y*qStar o Z Q k y - 2*P Z y*q1Star o Z Q k y < 0 := by
  have ha := sub_pos.mpr ho
  have hl' := sub_pos.mpr hl
  have hw' := sub_pos.mpr hw
  have hy : 0 < y := by linarith
  have hy' : 0 < y-1 := by linarith
  have hH : 0 < H o Z y := by rw [H_factor]; positivity
  calc
    _ ≤ -(1-k*(Z-o))*Q*H o Z y := by
      rw [← sub_nonneg]
      have h : 0 ≤ Q*k*((y-o)*H o Z y + 2*(Z-y)^2*(2*(o-1)*y+(y-o))) := by positivity
      unfold H P P1 qStar q1Star at *
      convert h using 1
      ring
    _ < 0 := by rw [neg_mul, neg_mul]; exact neg_neg_of_pos (by have := sub_pos.mpr hv; positivity)

/-- Dimensionless quantities in (7). -/
def eta (o Z : ℝ) := (o-1)/(Z-o)
def iota (o Z : ℝ) := 1/(Z-o)
def gamma (U Q : ℝ) := U/Q^2
def bmin (Z U B A Q : ℝ) := -(V U B Z)/(2*A*Q)

structure Seven (o Z U Q ϖ : ℝ) : Prop where
  short : eta o Z < 1
  small : ϖ < 1
  slope : ϖ*(1+4*eta o Z + 2*iota o Z) < 3
  barrier : (4*ϖ+2*ϖ^2)*(eta o Z + iota o Z) < gamma U Q*(1+eta o Z)

theorem g0_bound (ho : 1 < o) (hl : o < y) (hw : y < Z) (hk : 0 ≤ k)
    (h7 : Seven o Z U Q (k*(Z-o))) :
    k*g0 o Z y - 3*(y-o) < 0 := by
  have ht := sub_pos.mpr (hl.trans hw)
  have he : o-1 < Z-o := by
    simpa using (div_lt_iff₀ ht).mp h7.short
  have ho0 : 0 < o := by linarith
  have hP : 0 < P1 Z o := by
    unfold P1
    nlinarith [mul_lt_mul_of_pos_left he ho0, mul_pos (sub_pos.mpr ho) ht]
  have hs : k*((Z-o)+4*(o-1)+2) < 3 := by
    have hh := h7.slope
    unfold eta iota at hh
    field_simp at hh
    linarith
  have hL := sub_pos.mpr hl
  have h : g0 o Z y ≤ (y-o)*((Z-o)+4*(o-1)+2) := by
    unfold g0
    nlinarith [mul_pos hL (sub_pos.mpr hw)]
  linarith only [mul_le_mul_of_nonneg_left h hk, mul_lt_mul_of_pos_left hs hL]

/-- The factor l/(a₀+l) ≤ θ/(a₀+θ) clears directly by (Z-y)(o-1) ≥ 0. -/
theorem R_bound (ho : 1 < o) (hl : o < y) (hw : y < Z) (hk : 0 ≤ k)
    (h7 : Seven o Z U Q (k*(Z-o))) :
    R o Z k y / (y-1)^2 < gamma U Q := by
  have ha := sub_pos.mpr ho
  have hl' := sub_pos.mpr hl
  have hw' := sub_pos.mpr hw
  have hy : 0 < y := by linarith
  have ho0 : 0 < o := by linarith
  have hy' : 0 < y-1 := by linarith
  have ht := sub_pos.mpr (hl.trans hw)
  have hZ : 0 < Z-1 := by linarith
  have hb : (4*(k*(Z-o))+2*(k*(Z-o))^2)*o < gamma U Q*(Z-1) := by
    have hh := h7.barrier
    unfold eta iota at hh
    field_simp at hh
    linarith
  rw [div_lt_iff₀ (by positivity)]
  apply lt_of_mul_lt_mul_right _ hZ.le
  calc
    R o Z k y * (Z-1) ≤ k*(y-o)*(2*(y-1)*o*(2+k*(Z-o)))*(Z-1) := by
      unfold R
      have h1 : 2*(o-1)*y+(y-o) ≤ 2*(y-1)*o := by linarith
      have h2 : k*(Z-y) ≤ k*(Z-o) := by gcongr
      have h3 := mul_le_mul h1 (add_le_add_right h2 2) (by positivity) (by positivity)
      have h4 : 0 ≤ k*(y-o)*y*(y-1) := by positivity
      exact mul_le_mul_of_nonneg_right
        (mul_le_mul_of_nonneg_left (le_trans (sub_le_self _ h4) h3) (by positivity)) hZ.le
    _ ≤ ((4*(k*(Z-o))+2*(k*(Z-o))^2)*o)*(y-1)^2 := by
      have h : (y-o)*(Z-1) ≤ (Z-o)*(y-1) := by nlinarith [mul_pos hw' ha]
      have hm := mul_le_mul_of_nonneg_left h (show 0 ≤ k*(2*(y-1)*o*(2+k*(Z-o))) by positivity)
      linarith only [hm]
    _ < _ := by linarith only [mul_lt_mul_of_pos_right hb (sq_pos_of_pos hy')]

theorem potential_factor (o Z U Q k y : ℝ) :
    qStar o Z Q k y * V1Star o Z U Q k y - Q*k*P1 Z y =
      qStar o Z Q k y * ((-U + Q^2*R o Z k y/(y-1)^2)/y^2)
      + Q*(k*g0 o Z y - 3*(y-o)) := by
  unfold V1Star qStar g0 P1
  ring

/-- Bend constraints on the open interval. The straight case needs no small-η hypothesis. -/
def Allowed (o Z U Q k : ℝ) : Prop :=
  (k = 0 ∧ 0 ≤ U) ∨ (0 ≤ k ∧ Seven o Z U Q (k*(Z-o)))

theorem Allowed.nonneg (h : Allowed o Z U Q k) : 0 ≤ k := by
  rcases h with ⟨rfl,_⟩ | ⟨h,_⟩
  · exact le_rfl
  · exact h

theorem Allowed.small (h : Allowed o Z U Q k) : k*(Z-o) < 1 := by
  rcases h with ⟨rfl,_⟩ | ⟨_,h⟩
  · simp
  · exact h.small

theorem potential_bound (ho : 1 < o) (hl : o < y) (hw : y < Z) (hQ : 0 < Q)
    (h : Allowed o Z U Q k) :
    qStar o Z Q k y * V1Star o Z U Q k y - Q*k*P1 Z y < 0 := by
  rw [potential_factor]
  have hk := h.nonneg
  have hw' := sub_pos.mpr hw
  have hl' := sub_pos.mpr hl
  have hq : 0 < qStar o Z Q k y := by unfold qStar; positivity
  apply add_neg_of_nonpos_of_neg
  · apply mul_nonpos_of_nonneg_of_nonpos hq.le
    apply div_nonpos_of_nonpos_of_nonneg _ (sq_nonneg _)
    rcases h with ⟨rfl,hU⟩ | ⟨_,h7⟩
    · simp [R, hU]
    have hr := R_bound ho hl hw hk h7
    unfold gamma at hr
    rw [mul_div_assoc]
    linarith only [(lt_div_iff₀ (sq_pos_of_pos hQ)).mp hr]
  · apply mul_neg_of_pos_of_neg hQ
    rcases h with ⟨rfl,_⟩ | ⟨_,h7⟩
    · rw [zero_mul]; linarith
    · exact g0_bound ho hl hw hk h7

theorem right_bulk_nonpos (ho : 1 < o) (hl : o < y) (hw : y < Z) (hQ : 0 < Q)
    (h : Allowed o Z U Q k) (B : ℝ) {normD norm : ℝ}
    (hD : 0 ≤ normD) (hn : 0 ≤ norm) :
    bulk (P Z y) (P1 Z y) 1 0 0 (qStar o Z Q k y) (q1Star o Z Q k y)
      (-2*Q*k) 0 (VStar o Z U B Q k y) (V1Star o Z U Q k y) normD norm ≤ 0 := by
  have h1 := kinetic_bound ho hl hw hQ h.nonneg h.small
  have h2 := potential_bound ho hl hw hQ h
  unfold bulk
  linarith only [mul_nonpos_of_nonpos_of_nonneg h1.le hD, mul_nonpos_of_nonpos_of_nonneg h2.le hn]

theorem bend_allowed (hoZ : o < Z) (hϖ : 0 ≤ ϖ) (h7 : Seven o Z U Q ϖ) :
    Allowed o Z U Q (ϖ/(Z-o)) := by
  have ht := sub_pos.mpr hoZ
  refine Or.inr ⟨by positivity, ?_⟩
  rw [div_mul_cancel₀ _ ht.ne']
  exact h7

theorem horizon_identity (ho : 1 < o) (hoZ : o < Z) (hA : Q*(Z-o) = Z*(Z-1)*A) :
    VStar o Z U B Q (ϖ/(Z-o)) Z = V U B Z + 2*A*Q*ϖ := by
  have ht := sub_pos.mpr hoZ
  have hz : 0 < Z := by linarith
  have hz1 := sub_pos.mpr (ho.trans hoZ)
  unfold VStar
  field_simp
  linear_combination 2*Q*ϖ*hA

theorem horizon_positive (ho : 1 < o) (hoZ : o < Z) (hQ : 0 < Q)
    (hA : Q*(Z-o) = Z*(Z-1)*A) (hb : bmin Z U B A Q < ϖ) :
    0 < VStar o Z U B Q (ϖ/(Z-o)) Z := by
  have hAp : 0 < A := pos_of_mul_pos_right (hA ▸ mul_pos hQ (sub_pos.mpr hoZ))
    (mul_pos (by linarith) (sub_pos.mpr (ho.trans hoZ))).le
  rw [horizon_identity ho hoZ hA]
  unfold bmin at hb
  linarith only [(div_lt_iff₀ (by positivity)).mp hb]

def J (o Z U B Q k : ℝ) (a b c d : ℝ → ℝ) (t : ℝ) : ℝ :=
  current (P Z t) 1 (qStar o Z Q k t) (q1Star o Z Q k t)
    (VStar o Z U B Q k t) 0 (-2*Q*k) (a t) (b t) (c t) (d t)

/-- Real and imaginary parts of the right phase-removed equation at one point. -/
def SolvesAt (o Z U B Q k : ℝ) (a b c d : ℝ → ℝ) (t : ℝ) : Prop :=
  HasDerivAt a (c t) t ∧ HasDerivAt b (d t) t ∧ ∃ X Y : ℝ,
    HasDerivAt c X t ∧ HasDerivAt d Y t ∧
    P Z t*X + P1 Z t*c t = VStar o Z U B Q k t*a t +
      (2*qStar o Z Q k t*d t + q1Star o Z Q k t*b t) ∧
    P Z t*Y + P1 Z t*d t = VStar o Z U B Q k t*b t -
      (2*qStar o Z Q k t*c t + q1Star o Z Q k t*a t)

variable {a b c d : ℝ → ℝ}

theorem derivative_nonpos (ho : 1 < o) (hl : o < y) (hw : y < Z) (hQ : 0 < Q)
    (h : Allowed o Z U Q k) (hs : SolvesAt o Z U B Q k a b c d y) :
    DifferentiableAt ℝ (J o Z U B Q k a b c d) y ∧
      deriv (J o Z U B Q k a b c d) y ≤ 0 := by
  obtain ⟨ha,hb,X,Y,hc,hd,hx,hy⟩ := hs
  have hj := current_derivative (σ := 1) (f1 := fun _ => 0) (q2 := fun _ => -2*Q*k)
    (P_derivative Z y) (hasDerivAt_const y 1) (hasDerivAt_const y 0)
    (qStar_derivative o Z Q k y) (q1Star_derivative o Z Q k y) (hasDerivAt_const y (-2*Q*k))
    (VStar_derivative (ho.trans hl) o Z U B Q k) ha hb hc hd
    (by simpa only [one_mul] using hx) (by simpa only [one_mul] using hy)
  refine ⟨hj.differentiableAt, ?_⟩
  unfold J
  rw [hj.deriv]
  exact right_bulk_nonpos ho hl hw hQ h B (by positivity) (by positivity)

theorem matching_identity (o Z U B Q k : ℝ) (a b c d : ℝ → ℝ) :
    J o Z U B Q k a b c d o =
      -P Z o * (Q*(1+k*(Z-o))) * (a o*c o+b o*d o) -
        P Z o*Q*k*((a o)^2+(b o)^2) := by
  unfold J current qStar q1Star
  ring

theorem matching_term (ho : 1 < o) (hoZ : o < Z) (hQ : 0 < Q) (hk : 0 ≤ k)
    (a b : ℝ → ℝ) :
    -P Z o*Q*k*((a o)^2+(b o)^2) ≤ 0 := by
  have hP : 0 < P Z o := by
    unfold P
    have := sub_pos.mpr ho
    have := sub_pos.mpr hoZ
    have : 0 < o := by linarith
    positivity
  rw [neg_mul, neg_mul, neg_mul]
  exact neg_nonpos.mpr (by positivity)

theorem horizon_current (o Z U B Q k : ℝ) (a b c d : ℝ → ℝ) :
    J o Z U B Q k a b c d Z = Q*(Z-o)*VStar o Z U B Q k Z*((a Z)^2+(b Z)^2) := by
  unfold J current P qStar
  ring

/-- Antitonicity on the closed interval, including the horizon by continuity. -/
theorem current_antitone (ho : 1 < o) (hQ : 0 < Q) (h : Allowed o Z U Q k)
    (hs : ∀ t ∈ Set.Ioo o Z, SolvesAt o Z U B Q k a b c d t)
    (hc : ContinuousOn (J o Z U B Q k a b c d) (Set.Icc o Z)) :
    AntitoneOn (J o Z U B Q k a b c d) (Set.Icc o Z) := by
  apply antitoneOn_of_deriv_nonpos (convex_Icc o Z) hc
  · rw [interior_Icc]
    intro t ht
    exact (derivative_nonpos ho ht.1 ht.2 hQ h (hs t ht)).1.differentiableWithinAt
  · rw [interior_Icc]
    intro t ht
    exact (derivative_nonpos ho ht.1 ht.2 hQ h (hs t ht)).2

/-- Abstract matching theorem. The module on the left supplies hleft. -/
theorem incompatible (ho : 1 < o) (hoZ : o < Z) (hQ : 0 < Q) (h : Allowed o Z U Q k)
    (hv : 0 < VStar o Z U B Q k Z)
    (hs : ∀ t ∈ Set.Ioo o Z, SolvesAt o Z U B Q k a b c d t)
    (hc : ContinuousOn (J o Z U B Q k a b c d) (Set.Icc o Z))
    (hr : 0 < (a Z)^2+(b Z)^2)
    (hleft : 0 ≤ a o*c o+b o*d o) : False := by
  have hj := current_antitone ho hQ h hs hc (Set.left_mem_Icc.mpr hoZ.le)
    (Set.right_mem_Icc.mpr hoZ.le) hoZ.le
  rw [horizon_current, matching_identity] at hj
  have ht := sub_pos.mpr hoZ
  have hk := h.nonneg
  have hP : 0 < P Z o := by
    unfold P
    have := sub_pos.mpr ho
    have : 0 < o := by linarith
    positivity
  have h0 : 0 ≤ P Z o*(Q*(1+k*(Z-o)))*(a o*c o+b o*d o) := by positivity
  linarith only [hj,h0,matching_term ho hoZ hQ hk a b,mul_pos (mul_pos (mul_pos hQ ht) hv) hr]

theorem bent_contradiction (ho : 1 < o) (hoZ : o < Z) (hQ : 0 < Q)
    (hA : Q*(Z-o) = Z*(Z-1)*A) (hV : V U B Z ≤ 0)
    (hb : bmin Z U B A Q < ϖ) (h7 : Seven o Z U Q ϖ)
    (hs : ∀ t ∈ Set.Ioo o Z, SolvesAt o Z U B Q (ϖ/(Z-o)) a b c d t)
    (hc : ContinuousOn (J o Z U B Q (ϖ/(Z-o)) a b c d) (Set.Icc o Z))
    (hr : 0 < (a Z)^2+(b Z)^2)
    (hleft : 0 ≤ a o*c o+b o*d o) : False := by
  have hAp : 0 < A := pos_of_mul_pos_right (hA ▸ mul_pos hQ (sub_pos.mpr hoZ))
    (mul_pos (by linarith) (sub_pos.mpr (ho.trans hoZ))).le
  have hv : 0 ≤ ϖ := le_trans (div_nonneg (neg_nonneg.mpr hV) (by positivity)) hb.le
  exact incompatible ho hoZ hQ (bend_allowed hoZ hv h7)
    (horizon_positive ho hoZ hQ hA hb) hs hc hr hleft

theorem straight_contradiction (ho : 1 < o) (hoZ : o < Z) (hQ : 0 < Q)
    (hU : 0 ≤ U) (hv : 0 < V U B Z)
    (hs : ∀ t ∈ Set.Ioo o Z, SolvesAt o Z U B Q 0 a b c d t)
    (hc : ContinuousOn (J o Z U B Q 0 a b c d) (Set.Icc o Z))
    (hr : 0 < (a Z)^2+(b Z)^2)
    (hleft : 0 ≤ a o*c o+b o*d o) : False := by
  exact incompatible ho hoZ hQ (Or.inl ⟨rfl,hU⟩)
    (by simpa [VStar] using hv) hs hc hr hleft

end KdsAll.Right
