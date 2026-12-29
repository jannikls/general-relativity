import KdsAll
import KdsKernelSeal

noncomputable section
namespace KdsNonlinear
open KdsAll KdsAll.Geometry Matrix
set_option maxHeartbeats 2400000

variable {x c : ℝ}

theorem mass_pos (t : Triangle x c) : 0 < M x c := by
  have := t.c0
  have := t.x0
  have := t.W_pos
  unfold M
  positivity

theorem bounded_spin (t : Triangle x c) :
    (1/W x c)*(a x c)^2 < 7-4*Real.sqrt 3 := by
  rw [t.a_sq, one_div, inv_mul_eq_div]
  exact t.α_lt

theorem carter_det (t : Triangle x c) (hx : 0 < x) :
    (KdsKernelSeal.poleMatrix (M x c) (a x c) (1/W x c)).det < 0 := by
  rw [KdsKernelSeal.determinant]
  have hM := mass_pos t
  have ha := t.a_pos hx
  have hX := KdsKernelSeal.X_pos (a x c) (one_div_pos.mpr t.W_pos).le
  exact mul_neg_of_neg_of_pos (mul_neg_of_neg_of_pos
    (mul_neg_of_neg_of_pos (by norm_num) hM) (by positivity)) (by positivity)

theorem no_extra_charges (t : Triangle x c) (hx : 0 < x) (nut b u v p q : ℝ)
    (north : KdsKernelSeal.regular (M x c) (a x c) (1/W x c) nut b u v
      (KdsKernelSeal.jet (a x c) p))
    (south : KdsKernelSeal.regular (M x c) (a x c) (1/W x c) nut b u v
      (KdsKernelSeal.jet (-(a x c)) q)) :
    nut = 0 ∧ b = 0 ∧ u = 0 ∧ v = 0 ∧ p = 0 ∧ q = 0 :=
  KdsKernelSeal.eliminate (mass_pos t) (t.a_pos hx).ne' (one_div_pos.mpr t.W_pos).le north south

def disk (m a₀ H : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  let Z := 1+H*a₀^2
  !![2, 2*m*a₀, Z^2, 0;
    -2, -2*m*a₀, Z^2, 0;
     4*H*a₀, 2*m*(H*a₀^2-1), 0, Z^2;
    -4*H*a₀, -2*m*(H*a₀^2-1), 0, Z^2]

theorem disk_det (m a₀ H : ℝ) : (disk m a₀ H).det = 16*m*(1+H*a₀^2)^5 := by
  rw [Matrix.det_succ_row_zero (n := 3)]
  simp [Fin.sum_univ_succ, Matrix.det_fin_three, Matrix.submatrix_apply, disk, Fin.succAbove]
  ring

theorem disk_positive (t : Triangle x c) : 0 < (disk (M x c) (a x c) (1/W x c)).det := by
  rw [disk_det]
  have := mass_pos t
  have := t.W_pos
  positivity

def qprime (x c : ℝ) (outer : Bool) : ℝ :=
  if outer then -(c-x)*(c-1)*(c+d x c)/W x c else (1-x)*(c-1)*(1+d x c)/W x c

theorem slopes (t : Triangle x c) (i : Bool) : qprime x c i ≠ 0 := by
  have h := sub_pos.mpr t.x1
  have k := sub_pos.mpr t.c1
  have l := sub_pos.mpr (t.x1.trans t.c1)
  have := t.W_pos
  have := t.d_pos
  have := t.c0
  cases i
  · simp only [qprime, Bool.false_eq_true, ite_false]
    positivity
  · simp only [qprime, ite_true]
    exact div_ne_zero (mul_ne_zero (mul_ne_zero (neg_ne_zero.mpr l.ne') k.ne')
      (by positivity)) (by positivity)

def cornerRows (m a₀ H p q r s : ℝ) : Matrix (Fin 4) (Fin 4) ℝ :=
  let Z := 1+H*a₀^2
  !![p/Z^2, 0, 0, 0;
     0, q/Z^2, 0, 0;
     r, 0, 2/Z^2, 0;
     0, s, 0, 2/Z^2] * disk m a₀ H

theorem corner_formula (m a₀ H p q r s : ℝ) (hz : 0 < 1+H*a₀^2) :
    (cornerRows m a₀ H p q r s).det = 64*m*p*q/(1+H*a₀^2)^3 := by
  unfold cornerRows
  dsimp only
  rw [Matrix.det_mul, disk_det, Matrix.det_succ_row_zero (n := 3)]
  simp [Fin.sum_univ_succ, Matrix.det_fin_three, Matrix.submatrix_apply, Fin.succAbove]
  field_simp
  ring

theorem four_corners (t : Triangle x c) (i j : Bool) (r s : ℝ) :
    (cornerRows (M x c) (a x c) (1/W x c) (qprime x c i) (qprime x c j) r s).det ≠ 0 := by
  have := t.W_pos
  have := mass_pos t
  rw [corner_formula _ _ _ _ _ _ _ (by positivity)]
  exact div_ne_zero (mul_ne_zero (mul_ne_zero (by positivity) (slopes t i)) (slopes t j))
    (by positivity)

theorem trapping_radial {u v w z s : ℝ} (hw : 0 < w) (hz : 0 < z)
    (hs : w < s) (hv : s ≤ v) (hu : v < u) :
    0 < u^2+v^2+w^2+z^2-(u+v+w-z)^2/2+s*(u+v+w-z) := by
  have := hw.trans hs
  have := lt_of_lt_of_le this hv
  have := this.trans hu
  have h1 : 0 < u+v-s := by linarith
  have h2 := sub_pos.mpr hs
  rw [show u^2+v^2+w^2+z^2-(u+v+w-z)^2/2+s*(u+v+w-z) =
    (u-v)^2/2+(w+z)^2/2+(u+v)*(s-w)+w*s+z*(u+v-s) by ring]
  positivity

/-- The restriction to cubics in the monomial basis. -/
def block (b e c₁ d₁ k l g : ℂ) : Matrix (Fin 4) (Fin 4) ℂ :=
  !![g, 2*l-c₁, 2*d₁, 0;
    -6*k, g-2*e, 4*l, 6*d₁;
    -6*b, -4*k, g-2*e, 6*l+3*c₁;
    0, -2*b, -2*k, g]

def ts (b e d₁ k l g : ℂ) :=
  (g*(g-2*e)+12*b*d₁)^2+8*k*l*g*(5*g-6*e)+96*g*(d₁*k^2-b*l^2)+144*k*l*(k*l-2*b*d₁)

theorem block_det (b e c₁ d₁ k l g : ℂ) :
    (block b e c₁ d₁ k l g).det = ts b e d₁ k l g - 36*c₁^2*k^2 := by
  rw [Matrix.det_succ_row_zero (n := 3)]
  simp [Fin.sum_univ_succ, Matrix.det_fin_three, Matrix.submatrix_apply,
    block, Fin.succAbove, ts]
  ring

open Complex in
theorem radial_correction (H a₀ m ω l g : ℂ) :
    (block H (1-H*a₀^2) (-2*m) (a₀^2) (I*ω) (-I*a₀*l) (-g)).det =
    (block (H*a₀^2) (H*a₀^2-1) 0 1 (a₀*ω) l g).det+144*m^2*ω^2 := by
  rw [block_det, block_det]
  unfold ts
  have hi := Complex.I_sq
  linear_combination (-96*a₀^2*g*ω^2-144*m^2*ω^2+96*H*a₀^2*g*l^2-
    8*a₀*ω*l*g*(5*g-6*(H*a₀^2-1))+
    144*a₀*ω*l*(a₀*ω*l*(I^2-1)+2*H*a₀^2)) * hi

theorem real_radial (D m ω : ℝ) (hd : 0 < D) : 0 < D+144*m^2*ω^2 := by
  positivity

theorem angular_orders (m : ℤ) :
    4 ≤ max 0 (2+m) + max 0 (2-m) := by omega

/-- A cubic cannot have the two required endpoint multiplicities. -/
theorem angular_cubic (m : ℤ) (p : Polynomial ℂ)
    (degree : p.natDegree ≤ 3)
    (roots : (Polynomial.X - 1 : Polynomial ℂ) ^ (2+m).toNat *
      (Polynomial.X + 1) ^ (2-m).toNat ∣ p) : p = 0 := by
  by_contra hp
  have hl := Polynomial.natDegree_le_of_dvd roots hp
  have ha : (Polynomial.X - 1 : Polynomial ℂ) ≠ 0 := by
    simpa using Polynomial.X_sub_C_ne_zero (1 : ℂ)
  have hb : (Polynomial.X + 1 : Polynomial ℂ) ≠ 0 := by
    simpa using Polynomial.X_sub_C_ne_zero (-1 : ℂ)
  have hd : (Polynomial.X - 1 : Polynomial ℂ).natDegree = 1 := by
    simpa using Polynomial.natDegree_X_sub_C (1 : ℂ)
  have he : (Polynomial.X + 1 : Polynomial ℂ).natDegree = 1 := by
    simp
  rw [Polynomial.natDegree_mul (pow_ne_zero _ ha) (pow_ne_zero _ hb),
    Polynomial.natDegree_pow, Polynomial.natDegree_pow, hd, he, mul_one, mul_one] at hl
  omega

theorem spherical (g l : ℂ) :
    (block 0 (-1) 0 1 0 l g).det = (g*(g+2))^2 := by
  rw [block_det]
  unfold ts
  ring

def staticProduct (j : ℂ) := (block 0 (-1) 0 1 0 0 4).det + 144*j^2

theorem upper_zero : 0 < (2*Complex.I).im ∧ staticProduct (2*Complex.I) = 0 := by
  constructor
  · simp
  · unfold staticProduct
    rw [spherical, mul_pow (2 : ℂ) Complex.I, Complex.I_sq]
    norm_num

theorem static_factor (j : ℂ) :
    staticProduct j = 144*(j-2*Complex.I)*(j+2*Complex.I) := by
  unfold staticProduct
  rw [spherical]
  linear_combination 576*Complex.I_sq

theorem static_away (j : ℂ) (h : 0 ≤ j.im) (h' : j ≠ 2*Complex.I) :
    staticProduct j ≠ 0 := by
  have hn : j+2*Complex.I ≠ 0 := by
    intro hz
    have := congrArg Complex.im hz
    simp at this
    linarith
  rw [static_factor]
  exact mul_ne_zero (mul_ne_zero (by norm_num) (sub_ne_zero.mpr h')) hn

/-- The excluded real boundary witness after the analytic reduction.
The exchanged solution must allow the traces for each admissible bend. -/
def Boundary (x c : ℝ) : Prop :=
  ∃ Ω m τ L₀ k₁ k₂ : ℝ, Window x c Ω m ∧ (m = 1 ∨ 2 ≤ m) ∧
    Charts.ClosedValue m 0 (α x c) L₀ ∧
    Charts.ClosedValue m (a x c*Ω) (α x c) (angular x c L₀ k₁ k₂ 1 Ω) ∧
    0 < τ ∧ τ ≤ 1 ∧
    let ω := τ*Ω
    let p := τ*m
    let b := n x c*angular x c L₀ k₁ k₂ τ ω+Z x c+1
    ∀ k, Right.Allowed (o x c ω p) (Z x c) (U x c ω p) (Q x c ω p) k →
      0 < Right.VStar (o x c ω p) (Z x c) (U x c ω p) b (Q x c ω p) k (Z x c) →
      ∃ l r, Matched (o x c ω p) (Z x c) (U x c ω p) b (Q x c ω p) k l r

theorem boundary_empty (x c : ℝ) : ¬ Boundary x c := by
  rintro ⟨Ω,m,τ,L₀,k₁,k₂,w,hm,h₀,h₁,hτ,hτ',tr⟩
  obtain ⟨k,hk,hz,hno⟩ := w.exclusion hm h₀ h₁ hτ hτ'
  obtain ⟨l,r,hlr⟩ := tr k hk hz
  exact hno l r hlr

section Modes
variable {F W₁ C B : Type*}
  [AddCommGroup F] [Module ℂ F] [AddCommGroup W₁] [Module ℂ W₁]
  [AddCommGroup C] [Module ℂ C]

def shift (L : F →ₗ[ℂ] F) (σ : ℂ) (u : F) := L u + (Complex.I*σ) • u

/-- Abstract data on the extended product. The reduction and classification
are external hypotheses. P packages both complexified chiral tests. -/
structure Inputs (x c : ℝ) (E L : F →ₗ[ℂ] F) (P : F →ₗ[ℂ] C)
    (D : W₁ →ₗ[ℂ] F) (G : B → F) : Prop where
  domain : Triangle x c
  invariant : ∀ u, E u = 0 → E (L u) = 0
  reduction : ∀ σ : ℂ, 0 ≤ σ.im → ∀ u, E u = 0 →
    P (shift L σ u) = 0 → P u ≠ 0 → Boundary x c
  classification :
    (∀ i j r s, (cornerRows (M x c) (a x c) (1/W x c)
      (qprime x c i) (qprime x c j) r s).det ≠ 0) →
    ∀ u, E u = 0 → P u = 0 → ∃ b w, u = G b + D w
  stationary : ∀ b, L (G b) = 0
  gauge : ∀ w, L (D w) ∈ LinearMap.range D

variable {E L : F →ₗ[ℂ] F} {P : F →ₗ[ℂ] C} {D : W₁ →ₗ[ℂ] F} {G : B → F}

theorem kill_curvature (h : Inputs x c E L P D G) {σ : ℂ} (hs : 0 ≤ σ.im)
    (j : ℕ) (u : F) (he : E u = 0) (hj : (shift L σ)^[j] u = 0) : P u = 0 := by
  induction j generalizing u with
  | zero =>
    change u = 0 at hj
    rw [hj, map_zero]
  | succ j ih =>
    rw [Function.iterate_succ_apply] at hj
    have hh : E (shift L σ u) = 0 := by
      simp [shift, h.invariant u he, he]
    by_contra hn
    exact boundary_empty x c (h.reduction σ hs u he (ih _ hh hj) hn)

theorem generalized_nonzero (h : Inputs x c E L P D G) {σ : ℂ} (hs : 0 ≤ σ.im)
    (hn : σ ≠ 0) (j : ℕ) (u : F) (he : E u = 0)
    (hj : (shift L σ)^[j] u = 0) : u ∈ LinearMap.range D := by
  induction j generalizing u with
  | zero =>
    change u = 0 at hj
    rw [hj]
    exact Submodule.zero_mem _
  | succ j ih =>
    obtain ⟨b,w,hu⟩ := h.classification (four_corners h.domain) u he (kill_curvature h hs (j+1) u he hj)
    have hl : L u ∈ LinearMap.range D := by
      rw [hu, map_add, h.stationary, zero_add]
      exact h.gauge w
    rw [Function.iterate_succ_apply] at hj
    have hh : E (shift L σ u) = 0 := by
      simp [shift, h.invariant u he, he]
    have hv := (LinearMap.range D).sub_mem (ih _ hh hj) hl
    unfold shift at hv
    rw [add_sub_cancel_left] at hv
    have hw := (LinearMap.range D).smul_mem (Complex.I*σ)⁻¹ hv
    rw [inv_smul_smul₀ (mul_ne_zero Complex.I_ne_zero hn)] at hw
    exact hw

theorem generalized_zero (h : Inputs x c E L P D G) (j : ℕ) (u : F)
    (he : E u = 0) (hj : (⇑L)^[j] u = 0) : ∃ b w, u = G b + D w := by
  apply h.classification (four_corners h.domain) u he
  apply kill_curvature h (σ := 0) (by simp) j u he
  rw [show shift L 0 = ⇑L by funext v; simp [shift]]
  exact hj

theorem hpv (h : Inputs x c E L P D G) :
    KdsKernelSeal.HPV.assumption12 E L D G := by
  constructor
  · intro σ hs hn u he hm
    obtain ⟨w,hw⟩ := generalized_nonzero h hs hn 1 u he hm
    exact ⟨w,hw.symm⟩
  · exact generalized_zero h

/-- Lift the nonzero-frequency gauge representative without increasing order. -/
theorem lift_nonzero (h : Inputs x c E L P D G) (S : W₁ →ₗ[ℂ] W₁)
    (comm : ∀ v, D (S v) = L (D v)) (kill : ∀ v, D v = 0 → S v = 0)
    {σ : ℂ} (hs : 0 ≤ σ.im) (hn : σ ≠ 0) (j : ℕ) (u : F)
    (he : E u = 0) (hj : (shift L σ)^[j] u = 0) :
    ∃ v, D v = u ∧ (shift S σ)^[j] v = 0 := by
  obtain ⟨w, hw⟩ := generalized_nonzero h hs hn j u he hj
  let R : W₁ →ₗ[ℂ] W₁ := S + (Complex.I*σ) • LinearMap.id
  have hr : (⇑R) = shift S σ := rfl
  have hd : Function.Semiconj D R (shift L σ) := by
    intro v
    rw [hr]
    simp [shift, comm]
  let z := (⇑R)^[j] w
  have hz : D z = 0 := by
    dsimp only [z]
    rw [(hd.iterate_right j) w, hw, hj]
  have rz : R z = (Complex.I*σ) • z := by
    simp [R, kill z hz]
  have power : ∀ n : ℕ, (⇑R)^[n] z = (Complex.I*σ)^n • z := by
    intro n
    induction n with
    | zero => simp
    | succ n ih =>
      rw [Function.iterate_succ_apply', ih, map_smul, rz, smul_smul, pow_succ]
  refine ⟨w - ((Complex.I*σ)^j)⁻¹ • z, by simp [hz, hw], ?_⟩
  rw [← hr]
  have distrib : ∀ (n : ℕ) (d : ℂ), (⇑R)^[n] (w - d • z) =
      (⇑R)^[n] w - d • (⇑R)^[n] z := by
    intro n d
    induction n with
    | zero => rfl
    | succ n ih =>
      simp only [Function.iterate_succ_apply', ih, map_sub, map_smul]
  rw [distrib]
  change z - ((Complex.I*σ)^j)⁻¹ • (⇑R)^[j] z = 0
  rw [power, inv_smul_smul₀ (pow_ne_zero _ (mul_ne_zero Complex.I_ne_zero hn)), sub_self]

theorem lift_zero (h : Inputs x c E L P D G) (base : ∃ b, G b = 0) (S : W₁ →ₗ[ℂ] W₁)
    (comm : ∀ v, D (S v) = L (D v)) (kill : ∀ v, D v = 0 → S v = 0)
    (j : ℕ) (u : F) (he : E u = 0) (hj : (⇑L)^[j] u = 0) :
    ∃ b w, u = G b + D w ∧ (⇑S)^[j+1] w = 0 := by
  obtain ⟨b,w,hw⟩ := generalized_zero h j u he hj
  cases j with
  | zero =>
    change u = 0 at hj
    obtain ⟨b₀,hb⟩ := base
    exact ⟨b₀,0,by simp [hj, hb], by simp⟩
  | succ n =>
    refine ⟨b,w,hw,?_⟩
    rw [Function.iterate_succ_apply']
    apply kill
    have hd : Function.Semiconj D S L := comm
    rw [(hd.iterate_right (n+1)) w, Function.iterate_succ_apply]
    rw [hw, Function.iterate_succ_apply, map_add, h.stationary, zero_add] at hj
    exact hj

end Modes
end KdsNonlinear
