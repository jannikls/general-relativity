import KdsAll.Geometry

/-! The pointwise escape estimate of §6. The moduli are represented
by real numbers. The integrated identity itself is an analytic input. -/
noncomputable section
namespace KdsAll.Geometry

def aRes (x c r : ℝ) := res x c r 1 0
def bRes (x c r : ℝ) := -ξ x c r 0 1
def gap (x c : ℝ) := -4*aRes x c 1*aRes x c c - n x c*h x c
def ρ (x c : ℝ) := min 1 (gap x c/(4*dMinus x c*dPlus x c))
def kw (x c u : ℝ) := dMinus x c*(1-u)+dPlus x c*u
def kb (x c u : ℝ) := dMinus x c*βMinus x c*(1-u)+dPlus x c*βPlus x c*u
def bCost (x c : ℝ) :=
  βPlus x c ^ 2 + |bRes x c x*bRes x c (-d x c)|/(dMinus x c*dPlus x c)
def radius (x c m : ℝ) := 1+m*Real.sqrt (bCost x c/ρ x c)
def kinetic (x c u : ℝ) := kw x c u ^ 2 / (u*(1-u))
def omegaCoeff (x c u z : ℝ) :=
  kinetic x c u - 4*aRes x c x*aRes x c (-d x c) - n x c*h x c/z
def pCoeff (x c u : ℝ) :=
  4*bRes x c x*bRes x c (-d x c) - kb x c u ^ 2/(u*(1-u))
def 𝒟 (x c : ℝ) := 3*D₀ x c-5*N x c*(2*Z x c-1)/4
def constantCoeff (x c z K₀ : ℝ) :=
  1/4 + 𝒟 x c/(N x c*z)+15*Z x c*(z-1)/(4*z^2)+n x c*K₀/z

namespace Triangle
variable {x c : ℝ} (t : Triangle x c)
include t

theorem 𝒟_pos : 0 < 𝒟 x c := by
  unfold 𝒟
  linarith only [t.Z_margin, t.D₀_pos, sq_nonneg (1+x)]

theorem constant_pos {z K₀ : ℝ} (hz : 1 ≤ z) (hk : 0 ≤ K₀) :
    0 < constantCoeff x c z K₀ := by
  have := lt_of_lt_of_le zero_lt_one hz
  have := sub_nonneg.mpr hz
  have := lt_trans zero_lt_one t.Z_gt
  have := t.𝒟_pos
  have := t.N_pos
  have := t.n_pos
  unfold constantCoeff
  positivity

theorem residue_product :
    4*dMinus x c*dPlus x c - 4*aRes x c x*aRes x c (-d x c) =
    -4*aRes x c 1*aRes x c c := by
  have hs := t.residue_sum 1 0
  simp only [ξ, mul_zero] at hs
  unfold dMinus dPlus aRes
  linear_combination -4 * res x c x 1 0 * hs

theorem gap_ineq : h x c*(1+d x c)*(c-1)^2*(c-x) <
    4*W x c*(1+h x c)*(c^2+h x c) := by
  have hx := t.x0
  have hc := t.c0
  have hh := t.h_nn
  have hd := t.d_pos
  have hw : c^2 < W x c := by
    have := mul_pos hc (add_pos_of_pos_of_nonneg zero_lt_one hx)
    rw [t.W_eq]
    unfold D₀
    linarith only [this, hx, hh, sq_nonneg x]
  have h1 : 1+d x c < 4*c := by unfold d; linarith only [t.x1, t.c1]
  have hc1 := sub_pos.mpr t.c1
  have hcx := sub_pos.mpr (lt_trans t.x1 t.c1)
  calc
    _ ≤ 1*(4*c)*c^2*c := by
      gcongr <;> linarith only [t.h_le, t.x1, h1, hx]
    _ = 4*c^2*1*c^2 := by ring
    _ < 4*W x c*1*c^2 := by gcongr
    _ ≤ _ := by
      have := t.W_pos
      gcongr <;> linarith only [hh]

theorem gap_pos : 0 < gap x c := by
  have := t.d_pos
  have := t.c0
  have := t.W_pos
  have := sub_pos.mpr t.x1
  have := sub_pos.mpr t.c1
  have := sub_pos.mpr (lt_trans t.x1 t.c1)
  have he : gap x c = n x c *
      (4*W x c*(1+h x c)*(c^2+h x c)/((1+d x c)*(c-1)^2*(c-x))-h x c) := by
    unfold gap aRes res n N
    rw [D'_one, D'_c]
    field_simp
    ring
  rw [he]
  apply mul_pos t.n_pos
  rw [sub_pos, lt_div_iff₀ (by positivity)]
  linarith only [t.gap_ineq]

theorem ρ_pos : 0 < ρ x c :=
  lt_min zero_lt_one (div_pos t.gap_pos (mul_pos (mul_pos (by norm_num) t.dMinus_pos) t.dPlus_pos))

omit t in
theorem kinetic_bound {u : ℝ} (hu : 0 < u) (hu' : u < 1) :
    4*dMinus x c*dPlus x c ≤ kinetic x c u := by
  rw [kinetic, le_div_iff₀ (mul_pos hu (sub_pos.mpr hu'))]
  unfold kw
  linarith only [sq_nonneg (dMinus x c*(1-u)-dPlus x c*u)]

theorem kinetic_pos {u : ℝ} (hu : 0 < u) (hu' : u < 1) :
    0 < kinetic x c u :=
  lt_of_lt_of_le (mul_pos (mul_pos (by norm_num) t.dMinus_pos) t.dPlus_pos)
    (kinetic_bound (x := x) (c := c) hu hu')

theorem omega_bound {u z : ℝ} (hu : 0 < u) (hu' : u < 1) (hz : 1 ≤ z) :
    ρ x c * kinetic x c u ≤ omegaCoeff x c u z := by
  have hp : 0 < 4*dMinus x c*dPlus x c := mul_pos (mul_pos (by norm_num) t.dMinus_pos) t.dPlus_pos
  have hg : ρ x c * (4*dMinus x c*dPlus x c) ≤ gap x c :=
    (le_div_iff₀ hp).mp (min_le_right _ _)
  have hρ : ρ x c ≤ 1 := min_le_left _ _
  have hb := mul_le_mul_of_nonneg_left (kinetic_bound (x := x) (c := c) hu hu') (sub_nonneg.mpr hρ)
  have hn : n x c*h x c/z ≤ n x c*h x c :=
    div_le_self (mul_nonneg t.n_pos.le t.h_nn) hz
  unfold gap at hg
  unfold omegaCoeff
  linarith only [t.residue_product, hb, hg, hn]

theorem β_nn : 0 ≤ βMinus x c ∧ βMinus x c ≤ βPlus x c := by
  rcases t.x0.eq_or_lt with h | h
  · rw [← h, (static c).2.1, (static c).2.2]
    exact ⟨le_rfl, le_rfl⟩
  exact ⟨(t.β_order h).1.le, (t.β_order h).2.le⟩

theorem kb_bound {u : ℝ} (hu : 0 < u) (hu' : u < 1) :
    0 ≤ kb x c u ∧ kb x c u ≤ βPlus x c*kw x c u := by
  have := t.dMinus_pos
  have := t.dPlus_pos
  have := sub_pos.mpr hu'
  have := t.β_nn.1
  have := le_trans t.β_nn.1 t.β_nn.2
  unfold kb kw
  constructor
  · positivity
  · linarith only [mul_le_mul_of_nonneg_right
      (mul_le_mul_of_nonneg_left t.β_nn.2 t.dMinus_pos.le) (sub_nonneg.mpr hu'.le)]

theorem bCost_nn : 0 ≤ bCost x c :=
  add_nonneg (sq_nonneg _) (div_nonneg (abs_nonneg _) (mul_pos t.dMinus_pos t.dPlus_pos).le)

theorem p_bound {u : ℝ} (hu : 0 < u) (hu' : u < 1) :
    -(bCost x c * kinetic x c u) ≤ pCoeff x c u := by
  have hm := t.kb_bound hu hu'
  have hq := div_le_div_of_nonneg_right (pow_le_pow_left₀ hm.1 hm.2 2)
    (mul_pos hu (sub_pos.mpr hu')).le
  rw [mul_pow, mul_div_assoc] at hq
  have hb : 4*|bRes x c x*bRes x c (-d x c)| ≤
      |bRes x c x*bRes x c (-d x c)|/(dMinus x c*dPlus x c)*kinetic x c u := by
    have := mul_pos t.dMinus_pos t.dPlus_pos
    rw [div_mul_eq_mul_div, le_div_iff₀ this]
    linarith only [mul_le_mul_of_nonneg_left (kinetic_bound (x := x) (c := c) hu hu')
      (abs_nonneg (bRes x c x*bRes x c (-d x c)))]
  change _ ≤ βPlus x c ^ 2 * kinetic x c u at hq
  unfold pCoeff bCost
  linarith only [hq,hb,neg_le_abs (bRes x c x*bRes x c (-d x c))]

theorem cutoff {m p R : ℝ} (hp : 0 ≤ p) (hpm : p ≤ m) (hR : radius x c m ≤ R) :
    bCost x c*p^2 < ρ x c*R^2 := by
  have hm := hp.trans hpm
  have hb := t.bCost_nn
  have hρ := t.ρ_pos
  have hsq := Real.sq_sqrt (div_nonneg hb hρ.le)
  unfold radius at hR
  have hu : m*Real.sqrt (bCost x c/ρ x c) < R := by linarith only [hR]
  have ht := pow_lt_pow_left₀ hu (by positivity) (show (2:ℕ) ≠ 0 by decide)
  rw [mul_pow, hsq, ← mul_div_assoc, div_lt_iff₀ hρ] at ht
  linarith only [ht,mul_le_mul_of_nonneg_left (pow_le_pow_left₀ hp hpm 2) hb]

/-- At p=0, or above the explicit radius, even the lower bounds on the
two frequency coefficients give a positive total pointwise weight. -/
theorem escape {m p R z u K₀ : ℝ} (hp : 0 ≤ p) (hpm : p ≤ m)
    (hR : p = 0 ∨ radius x c m ≤ R)
    (hu : 0 < u) (hu' : u < 1) (hz : 1 ≤ z) (hk : 0 ≤ K₀) :
    0 < constantCoeff x c z K₀ + omegaCoeff x c u z*R^2 + pCoeff x c u*p^2 := by
  have h1 := t.constant_pos hz hk
  have h2 := mul_le_mul_of_nonneg_right (t.omega_bound hu hu' hz) (sq_nonneg R)
  have h3 := mul_le_mul_of_nonneg_right (t.p_bound hu hu') (sq_nonneg p)
  rcases hR with h | h
  · rw [h, zero_pow (by decide : (2:ℕ) ≠ 0), mul_zero, add_zero]
    exact add_pos_of_pos_of_nonneg h1 (le_trans
      (mul_nonneg (mul_pos t.ρ_pos (t.kinetic_pos hu hu')).le (sq_nonneg R)) h2)
  · linarith only [h1,h2,h3,mul_lt_mul_of_pos_right (t.cutoff hp hpm h) (t.kinetic_pos hu hu')]

end Triangle
end KdsAll.Geometry

namespace KdsAll.Geometry
variable {x c : ℝ}

/-- The complex extension of the real residue pencil. -/
def ξℂ (x c r p : ℝ) (ω : ℂ) : ℂ := aRes x c r * ω - ↑(bRes x c r*p)

def Aℂ (x c p : ℝ) (ω : ℂ) := ξℂ x c 1 p ω + ξℂ x c x p ω
def Bℂ (x c p : ℝ) (ω : ℂ) := -ξℂ x c c p ω - ξℂ x c x p ω

theorem ξ_real (x c r p ω : ℝ) : ξℂ x c r p ω = ↑(ξ x c r ω p) := by
  unfold ξℂ aRes bRes ξ res
  push_cast
  ring

theorem Triangle.complex_momentum (t : Triangle x c) (u p : ℝ) (ω : ℂ) :
    Aℂ x c p ω*(1-u)+Bℂ x c p ω*u = kw x c u*ω - ↑(kb x c u*p) := by
  have hm : bRes x c 1 + bRes x c x = dMinus x c*βMinus x c := by
    have hu := t.exchanged_A 0 1
    unfold A at hu
    unfold bRes
    linarith only [hu]
  have hp : -bRes x c c - bRes x c x = dPlus x c*βPlus x c := by
    have hu := t.exchanged_B 0 1
    unfold B at hu
    unfold bRes
    linarith only [hu]
  unfold kw kb Aℂ Bℂ ξℂ
  rw [← hm, ← hp]
  unfold aRes dMinus dPlus
  push_cast
  ring

theorem Triangle.complex_difference (t : Triangle x c) (p : ℝ) (ω : ℂ) :
    Aℂ x c p ω - Bℂ x c p ω = ξℂ x c x p ω - ξℂ x c (-d x c) p ω := by
  have hu : aRes x c 1 + aRes x c c + aRes x c x + aRes x c (-d x c) = 0 := by
    simpa only [aRes, ξ, mul_zero] using t.residue_sum 1 0
  have hv : bRes x c 1 + bRes x c c + bRes x c x + bRes x c (-d x c) = 0 := by
    unfold bRes
    linarith only [t.residue_sum 0 1]
  have hu' := congrArg Complex.ofReal hu
  have hv' := congrArg Complex.ofReal hv
  unfold Aℂ Bℂ ξℂ
  push_cast at hu' hv' ⊢
  linear_combination ω*hu' - (p:ℂ)*hv'

theorem combine_poles {A B e f u : ℂ} (he : A-B=e-f) (hu : u ≠ 0) (hu' : 1-u ≠ 0) :
    (e+f)^2 - A^2/u - B^2/(1-u) = 4*e*f - (A*(1-u)+B*u)^2/(u*(1-u)) := by
  rw [show (e+f)^2 = (A-B)^2+4*e*f by rw [he]; ring]
  field_simp
  ring

theorem Triangle.constant_eq (t : Triangle x c) (z K₀ : ℝ) :
    constantCoeff x c z K₀ =
      1/4 + 15*Z x c*(z-1)/(4*z^2) +
      (n x c*(K₀+3*(1-α x c))-5*(2*Z x c-1)/4)/z := by
  have he : n x c*(1-α x c) = D₀ x c/N x c := by
    have := t.W_pos
    have := t.N_pos
    unfold n α
    field_simp
    linarith only [t.W_eq]
  have := t.N_pos
  unfold constantCoeff 𝒟
  have h1 : (3*D₀ x c-5*N x c*(2*Z x c-1)/4)/N x c =
      3*(D₀ x c/N x c)-5*(2*Z x c-1)/4 := by field_simp
  have hd (a : ℝ) : a/(N x c*z)=a/N x c/z := by ring
  rw [hd, h1, ← he]
  ring

/-- The potential of the negative equation (2) in t=u, z=1+δu.
Here ℓ is the real coefficient k₁τa in the frozen expectation. -/
def energy (x c u z K₀ ℓ k₂ p : ℝ) (ω : ℂ) : ℂ :=
  Complex.ofReal (1/4 + 15*Z x c*(z-1)/(4*z^2)) +
  (Complex.ofReal (n x c)*(Complex.ofReal (K₀+3*(1-α x c))+ℓ*ω+Complex.ofReal (k₂*h x c)*ω^2)-
    Complex.ofReal (5*(2*Z x c-1)/4))/z +
  ((ξℂ x c x p ω+ξℂ x c (-d x c) p ω)^2 - Aℂ x c p ω^2/u - Bℂ x c p ω^2/(1-u))

theorem Triangle.energy_quadratic (t : Triangle x c)
    {u : ℝ} (hu : 0 < u) (hu' : u < 1) (z K₀ ℓ k₂ p : ℝ) :
    ∃ l : ℝ, ∀ ω : ℂ, energy x c u z K₀ ℓ k₂ p ω =
      ↑(constantCoeff x c z K₀ + pCoeff x c u*p^2) + l*ω -
      ↑(omegaCoeff x c u z + n x c*(1-k₂)*h x c/z)*ω^2 := by
  refine ⟨n x c*ℓ/z - 4*p*(aRes x c x*bRes x c (-d x c)+aRes x c (-d x c)*bRes x c x)
    + 2*p*kw x c u*kb x c u/(u*(1-u)), ?_⟩
  intro ω
  have hu0 : (u:ℂ) ≠ 0 := by exact_mod_cast hu.ne'
  have hu1 : (1:ℂ)-u ≠ 0 := by exact_mod_cast (sub_pos.mpr hu').ne'
  unfold energy
  rw [combine_poles (t.complex_difference p ω) hu0 hu1, t.complex_momentum, t.constant_eq]
  unfold pCoeff omegaCoeff kinetic ξℂ
  push_cast
  ring

open scoped ComplexConjugate

/-- Pairing with the conjugate frequency kills every real linear term. -/
theorem imaginary_part {ω : ℂ} (hω : 0 < ω.im) (b l q : ℝ) :
    -(conj ω*(b+l*ω-q*ω^2)).im/ω.im = b + q*‖ω‖^2 := by
  rw [div_eq_iff hω.ne', ← Complex.normSq_eq_norm_sq]
  simp only [Complex.mul_im, Complex.mul_re, Complex.conj_re, Complex.conj_im,
    Complex.sub_im, Complex.sub_re, Complex.add_im, Complex.add_re, Complex.ofReal_re,
    Complex.ofReal_im, Complex.normSq_apply, pow_two]
  ring

theorem Triangle.energy_escape (t : Triangle x c) {u z K₀ ℓ k₂ m p : ℝ} {ω : ℂ}
    (hu : 0 < u) (hu' : u < 1) (hz : 1 ≤ z) (hk : 0 ≤ K₀) (hk₂ : k₂ ≤ 1)
    (hp : 0 ≤ p) (hpm : p ≤ m) (hω : 0 < ω.im)
    (hR : p = 0 ∨ radius x c m ≤ ‖ω‖) :
    0 < -(conj ω * energy x c u z K₀ ℓ k₂ p ω).im / ω.im := by
  obtain ⟨l,he⟩ := t.energy_quadratic hu hu' z K₀ ℓ k₂ p
  rw [he, imaginary_part hω]
  have := t.n_pos
  have := sub_nonneg.mpr hk₂
  have := t.h_nn
  have := lt_of_lt_of_le zero_lt_one hz
  linarith only [t.escape hp hpm hR hu hu' hz hk,
    show 0 ≤ n x c*(1-k₂)*h x c/z*‖ω‖^2 by positivity]

/-- Pole substitution from (2) to the u coordinate. -/
theorem Triangle.exchange_coordinate (t : Triangle x c) (u : ℝ) (A B : ℂ) :
    let z := 1 + δ x c*u
    δ x c*A^2/(z-1:ℂ) + δ x c*B^2/(Z x c-z:ℂ) =
    A^2/u + B^2/(1-u) := by
  dsimp only
  have hd : (δ x c:ℂ) ≠ 0 := by exact_mod_cast t.δ_pos.ne'
  rw [show (↑(1+δ x c*u:ℝ):ℂ)-1 = ↑(δ x c)*u by push_cast; ring,
    show (↑(Z x c):ℂ)-↑(1+δ x c*u:ℝ) = ↑(δ x c)*(1-u) by unfold Z; push_cast; ring,
    mul_div_mul_left _ _ hd, mul_div_mul_left _ _ hd]

theorem Triangle.complex_indicial (t : Triangle x c) (p : ℝ) (ω : ℂ) :
    (Aℂ x c p ω).im = dMinus x c*ω.im ∧ (Bℂ x c p ω).im = dPlus x c*ω.im := by
  have ha := congrArg Complex.im (t.complex_momentum 0 p ω)
  have hb := congrArg Complex.im (t.complex_momentum 1 p ω)
  constructor
  · simpa [kw, Complex.mul_im] using ha
  · simpa [kw, Complex.mul_im] using hb

/-- Each upper half-plane Frobenius denominator has modulus at least j². -/
theorem frobenius_row {A : ℂ} (ha : 0 ≤ A.im) {j : ℝ} (hj : 0 < j) :
    j^2 ≤ ‖(j:ℂ)*(j-2*Complex.I*A)‖ := by
  apply le_trans _ (Complex.re_le_norm _)
  simp only [Complex.mul_re, Complex.mul_im, Complex.sub_re, Complex.ofReal_re,
    Complex.ofReal_im, Complex.I_re, Complex.I_im, Complex.re_ofNat, Complex.im_ofNat]
  linarith only [mul_nonneg hj.le ha]

theorem Triangle.row_bound (t : Triangle x c) {ω : ℂ} (hω : 0 ≤ ω.im)
    (p : ℝ) {j : ℝ} (hj : 0 < j) :
    j^2 ≤ ‖(j:ℂ)*(j-2*Complex.I*Aℂ x c p ω)‖ ∧
    j^2 ≤ ‖(j:ℂ)*(j-2*Complex.I*Bℂ x c p ω)‖ := by
  obtain ⟨ha,hb⟩ := t.complex_indicial p ω
  exact ⟨frobenius_row (ha.symm ▸ mul_nonneg t.dMinus_pos.le hω) hj,
    frobenius_row (hb.symm ▸ mul_nonneg t.dPlus_pos.le hω) hj⟩

end KdsAll.Geometry
