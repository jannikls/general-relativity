import Warped
import Front

noncomputable section
namespace Joined
set_option autoImplicit false
set_option maxHeartbeats 2600000
open Set Exterior Front

def phi (p : ℝ) := 1+p/1000
def mass (p r : ℝ) := M (p/1000)+p^2*r^3/(24000*phi p)
def boost (p r : ℝ) := -d p*r^3
def potential (p : ℝ) := -p^2/(8000*phi p)
def rate (p r v : ℝ) := -y p*r^3*v
def action (T : ℝ) := T-T^2/2000

theorem legendre (p : ℝ) (hp : 0 ≤ p) :
    HasDerivAt action (phi p) (-p) ∧
    phi p*(-p)-action (-p) = 4*phi p*potential p := by
  have P : 0 < phi p := by unfold phi; positivity
  constructor
  · have D := hasDerivAt_id' (-p)
    convert D.sub ((D.pow 2).div_const 2000) using 1
    · rfl
    unfold phi
    ring
  · unfold action potential
    field_simp
    unfold phi
    ring

theorem root_formula (p r : ℝ) (hp : 0 ≤ p) :
    r*H p r = boost p r^2+2*r*(mass p r+boost p r) := by
  have P : 0 < 1+p/1000 := by positivity
  unfold H boost mass d phi L
  field_simp
  ring

theorem radial_profiles (p r : ℝ) (hp : 0 ≤ p) :
    HasDerivAt (mass p) (-r^2*potential p) r ∧
    HasDerivAt (boost p) (r^2*(-p/4+potential p)) r := by
  have P : 0 < 1+p/1000 := by positivity
  have D := (hasDerivAt_id' r).pow 3
  constructor
  · convert ((D.const_mul (p^2)).div_const (24000*phi p)).const_add (M (p/1000)) using 1
    · rfl
    unfold potential
    ring
  · convert D.const_mul (-d p) using 1
    · rfl
    unfold d L potential phi
    field_simp
    ring

theorem time_profiles (p r : ℝ) (hp : 0 ≤ p) :
    HasDerivAt (fun x => mass x r) (-(2*mass p r+boost p r)/(1000*phi p)) p ∧
    HasDerivAt (fun x => boost x r) (rate p r 1-boost p r/(1000*phi p)) p := by
  have P : 0 < 1+p/1000 := by positivity
  have A := hasDerivAt_id' p
  have B : HasDerivAt phi (1/1000) p := (A.div_const 1000).const_add 1
  have N := (A.pow 2).mul_const (r^3)
  have D := B.const_mul 24000
  constructor
  · have K := (hasDerivAt_const p (1:ℝ)).div (B.pow 2)
      (by exact pow_ne_zero 2 P.ne')
    convert K.add (N.div D (by dsimp [phi]; positivity)) using 1
    · rfl
    simp only [Pi.pow_apply]
    unfold mass boost d L M phi
    field_simp
    ring
  · have G := ((A.div_const 1000).div (B.const_mul 2) (by dsimp [phi]; positivity)).const_add 1
    have D' := ((A.mul G).div_const 12).neg.mul_const (r^3)
    convert D' using 1
    · rfl
    simp only [Pi.div_apply]
    unfold rate boost d y L phi
    field_simp
    ring

structure Data where
  p : ℝ
  r : ℝ
  J : ℝ
  v : ℝ
  A : ℝ → ℝ
  S : ℝ → ℝ
  hp : 0 ≤ p
  hr : 0 < r
  hj : J ≠ 0
  ha : A r ≠ 0
  sq : J^2 = r*H p r
  zero : S 0 = p
  ds : HasDerivAt S v 0
  dl : HasDerivAt A (A r * (-r*boost p r*rate p r v/J^3)) r

def point (D : Data) : Warped.Event where
  r := D.r
  m := mass D.p D.r
  c := boost D.p D.r
  J := D.J
  B := D.A D.r
  b := potential D.p
  t := -D.p/4
  φ := phi D.p
  v := D.v/(1000*phi D.p)
  Y := rate D.p D.r D.v
  dt := -D.v/4
  radius := D.hr
  lapse := D.ha
  scalar := by have := D.hp; unfold phi; positivity
  root := D.hj
  rootSq := D.sq.trans (root_formula D.p D.r D.hp)

def mixed (D : Data) (x : ℝ) := rate D.p x D.v * D.A D.r / D.A x

theorem mixed_derivative (D : Data) :
    HasDerivAt (mixed D) (Warped.yr (point D)) D.r := by
  have N := D.ha
  have P : 0 < 1+D.p/1000 := by have := D.hp; positivity
  have J := D.hj
  have H := (((hasDerivAt_id' D.r).pow 3).const_mul (-y D.p)).mul_const D.v
  convert (H.mul_const (D.A D.r)).div D.dl N using 1
  · rfl
  simp only [Warped.yr,Warped.br,point,rate,y,phi,Pi.pow_apply]
  field_simp
  ring

theorem time_curves (D : Data) :
    HasDerivAt (fun x => mass (D.S x) D.r)
      (-(2*(point D).m+(point D).c)*(point D).v) 0 ∧
    HasDerivAt (fun x => boost (D.S x) D.r)
      ((point D).Y-(point D).c*(point D).v) 0 := by
  obtain ⟨A,B⟩ := time_profiles D.p D.r D.hp
  rw [← D.zero] at A B
  constructor
  · convert A.comp 0 D.ds using 1
    · rfl
    rw [D.zero]
    simp only [point]
    ring
  · convert B.comp 0 D.ds using 1
    · rfl
    rw [D.zero]
    simp only [point,rate]
    ring

def chart (D : Data) : Warped.Chart (point D) where
  M := mass D.p
  C := boost D.p
  L := D.A
  Y := mixed D
  N := fun x => mass (D.S x) D.r
  Q := fun x => boost (D.S x) D.r
  T := fun x => -D.S x/4
  m0 := rfl
  c0 := rfl
  l0 := rfl
  y0 := by simp only [mixed,point,mul_div_cancel_right₀ _ D.ha]
  n0 := by rw [D.zero]; rfl
  q0 := by rw [D.zero]; rfl
  t0 := by rw [D.zero]; rfl
  rm := (radial_profiles D.p D.r D.hp).1
  rc := (radial_profiles D.p D.r D.hp).2
  rl := D.dl
  ry := mixed_derivative D
  dn := (time_curves D).1
  dq := (time_curves D).2
  dt := D.ds.neg.div_const 4

theorem joined (D : Data) :
    Warped.Solved (chart D) ∧
    Warped.pair (Warped.raw (chart D)) (Warped.raw (chart D)) = -D.p ∧
    HasDerivAt action (point D).φ (-D.p) ∧
    (point D).φ*(-D.p)-action (-D.p) = Warped.U (point D) ∧
    (0 < D.p → 0 < Warped.ricciSquare (chart D)) := by
  have S := Warped.metric_witness (point D) (chart D)
  obtain ⟨L,Q⟩ := legendre _ D.hp
  refine ⟨S,?_,L,Q,?_⟩
  · rw [S.1]
    simp only [point]
    ring
  · intro h
    apply Warped.strict _ _
    left
    simp only [point,potential,phi]
    exact div_ne_zero (neg_ne_zero.mpr (pow_ne_zero 2 h.ne')) (by positivity)


set_option maxHeartbeats 340000

theorem lapse_positive (s r : ℝ) : 0 < lapse s r := by
  obtain ⟨_,E,Z,A⟩ := switch s
  rcases le_or_gt s 0 with h|h
  · rw [(Z h).2.2]
    norm_num
  have I : 0 ≤ integral (P s) (Real.sqrt r) := by
    apply intervalIntegral.integral_nonneg (Real.sqrt_nonneg _)
    intro x _
    unfold integrand y d L
    positivity
  have T := (A h).2
  unfold lapse
  positivity

theorem normalized_switch (s r : ℝ) :
    HasDerivAt (fun x => P (s+x/lapse s r)) (deriv P s/lapse s r) 0 := by
  have D := (((switch s).1.differentiable (by simp)) s).hasDerivAt
  have A := ((hasDerivAt_id' (0:ℝ)).div_const (lapse s r)).const_add s
  convert D.comp_of_eq 0 A (by simp) using 1
  · rfl
  · ring

def Regular (s r : ℝ) := ∀ x ∈ Icc 0 (Real.sqrt r), 0 < H (P s) (x^2)

theorem signed_rad (s r : ℝ) (hr : 0 < r) (a : Regular s r) :
    rad (P s) r < 0 ∧ rad (P s) r ^ 2 = r*H (P s) r := by
  have A : 0 < H (P s) r := by
    simpa [Real.sq_sqrt hr.le] using a _ ⟨Real.sqrt_nonneg _,le_rfl⟩
  have R := mul_pos hr A
  unfold rad
  exact ⟨neg_neg_of_pos (Real.sqrt_pos.mpr R),by rw [neg_sq,Real.sq_sqrt R.le]⟩

theorem lapse_jet (s r : ℝ) (hr : 0 < r) (a : Regular s r) :
    HasDerivAt (lapse s)
      (lapse s r * (-r*boost (P s) r*rate (P s) r (deriv P s/lapse s r)/rad (P s) r^3)) r := by
  have A := lapse_positive s r
  have J := (signed_rad s r hr a).1.ne
  convert ((radial_integral (P s) r hr a).const_mul (deriv P s)).const_add 1 using 1
  · rfl
  · unfold boost rate
    field_simp

def outgoing (s r : ℝ) (hr : 0 < r) (a : Regular s r) : Data where
  p := P s
  r := r
  J := rad (P s) r
  v := deriv P s/lapse s r
  A := lapse s
  S := fun x => P (s+x/lapse s r)
  hp := (switch s).2.1
  hr := hr
  hj := (signed_rad s r hr a).1.ne
  ha := (lapse_positive s r).ne'
  sq := (signed_rad s r hr a).2
  zero := by simp
  ds := normalized_switch s r
  dl := lapse_jet s r hr a

def Realized (D : Data) (s : ℝ) : Prop :=
  Warped.Solved (chart D) ∧
  Warped.pair (Warped.raw (chart D)) (Warped.raw (chart D)) = -P s ∧
  HasDerivAt action (point D).φ (-P s) ∧
  (point D).φ*(-P s)-action (-P s) = Warped.U (point D) ∧
  (s ≤ 0 → (point D).m = 1 ∧ (point D).c = 0 ∧ (point D).B = 1 ∧
    Warped.ricciSquare (chart D) = 0) ∧
  (0 < s → 0 < Warped.ricciSquare (chart D))

theorem frozen (D : Data) (E : D.p = 0) (N : D.v = 0) :
    (point D).m = 1 ∧ (point D).c = 0 ∧ Warped.ricciSquare (chart D) = 0 := by
  have M0 : (point D).m = 1 := by simp [point,E,mass,M]
  have C0 : (point D).c = 0 := by simp [point,E,boost,d]
  have U0 : Warped.U (point D) = 0 := by simp [Warped.U,point,E,potential]
  have V0 : (point D).v = 0 := by simp [point,N]
  have R := Warped.ricci_identity (point D) (chart D)
  have P0 := (point D).scalar
  simp only [U0,Warped.jump,Warped.side,Warped.weight,V0,mul_zero,zero_mul,zero_div,
    sub_zero,add_zero,zero_pow (by decide : (2:ℕ) ≠ 0)] at R
  exact ⟨M0,C0,(mul_eq_zero.mp R).resolve_left (by positivity)⟩

theorem smooth_witness (s r : ℝ) (hr : 0 < r) (a : Regular s r) :
    Realized (outgoing s r hr a) s := by
  let D := outgoing s r hr a
  obtain ⟨W,T,L,B,Q⟩ := joined D
  obtain ⟨_,_,Z,O⟩ := switch s
  refine ⟨W,T,L,B,?_,fun h => Q (O h).1⟩
  intro h
  obtain ⟨E,N,K⟩ := Z h
  have V0 : D.v = 0 := by
    change deriv P s/lapse s r = 0
    rw [N,zero_div]
  obtain ⟨M0,C0,R⟩ := frozen D E V0
  exact ⟨M0,C0,K r,R⟩

theorem F_formula (p r : ℝ) :
    r*H p r = F r (p/1000) := by
  unfold H F Exterior.scale d
  ring

theorem bound_d (p r : ℝ) (hr : 2 ≤ r)
    (hp : p/1000 ∈ Icc 0 (cutoff r)) :
    10*d p^2*r^2 ≤ p := by
  have P : 0 ≤ p := by linarith [hp.1]
  obtain ⟨_,_,_,K⟩ := cap r _ hr hp
  have T : L (p/1000)*(Exterior.scale r*(p/1000)) ≤ 2 := by linarith
  obtain ⟨_,_,C,_⟩ := interval_bounds _ hr
  obtain ⟨_,_,A,B,_⟩ := profile_bounds _ hp.1 (by linarith [hp.2])
  have Z : 0 ≤ L (p/1000) := by linarith
  have R : 0 ≤ r := by linarith
  have U : L (p/1000)*p*r^3 ≤ 24 := by
    unfold Exterior.scale at T
    linarith
  have Q : L (p/1000)*p*r^2 ≤ 12 := by
    nlinarith [mul_le_mul_of_nonneg_right hr (show 0 ≤ L (p/1000)*p*r^2 by positivity)]
  have G : L (p/1000)^2*p*r^2 ≤ 14 := by
    nlinarith [mul_le_mul_of_nonneg_left Q Z,hp.2]
  unfold d
  nlinarith [mul_le_mul_of_nonneg_right G P]

theorem comparison (p r x : ℝ) (hx : 0 ≤ x) (h : x ≤ r)
    (bound : 10*d p^2*r^2 ≤ p) :
    H p r ≤ H p x := by
  have R := hx.trans h
  have U : 3*(r^5-x^5) ≤ 5*r^2*(r^3-x^3) := by
    have Q : 0 ≤ (r-x)^2*(2*r^3+4*r^2*x+6*r*x^2+3*x^3) := by positivity
    linarith
  have D : 0 ≤ r^3-x^3 := sub_nonneg.mpr (by gcongr)
  unfold H
  linarith [mul_le_mul_of_nonneg_left U (sq_nonneg (d p)),
    mul_le_mul_of_nonneg_right bound D]

theorem regular_on_branch (s r : ℝ) (hr : 2 ≤ r)
    (hp : P s/1000 ∈ Icc 0 (cutoff r)) (h : 0 < F r (P s/1000)) :
    Regular s r := by
  intro x hx
  have R : 0 < r := by linarith
  have U : x^2 ≤ r := by
    have K := pow_le_pow_left₀ hx.1 hx.2 2
    rwa [Real.sq_sqrt R.le] at K
  rw [← F_formula] at h
  exact lt_of_lt_of_le (pos_of_mul_pos_right h R.le)
    (comparison _ _ _ (sq_nonneg x) U (bound_d _ _ hr hp))

theorem full_branch (r : ℝ) (hr : 2 ≤ r) :
    ∃ a ∈ Ioo 0 (cutoff r), F r a = 0 ∧ slope r a < 0 ∧
      ∀ s : ℝ, P s/1000 < a → ∃ h : Regular s r,
        Realized (outgoing s r (by linarith) h) s := by
  obtain ⟨a,A,Z,D,_,W⟩ := global_fold _ hr
  refine ⟨a,A,Z,D,?_⟩
  intro s hs
  have E := (switch s).2.1
  have N : 0 ≤ P s/1000 := by positivity
  have K := regular_on_branch s r hr ⟨N,hs.le.trans A.2.le⟩ (W _ ⟨N,hs⟩)
  exact ⟨K,smooth_witness s r (by linarith) K⟩

end Joined
