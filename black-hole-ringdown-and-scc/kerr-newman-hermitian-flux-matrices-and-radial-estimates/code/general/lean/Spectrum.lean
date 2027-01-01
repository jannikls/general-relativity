import Geometry
namespace KN
noncomputable section
set_option maxHeartbeats 1500000

-- Angular analysis supplies a real eigenline and a reflected endomorphism.
section Line
variable {E : Type*} [AddCommGroup E] [Module ℝ E]
theorem scalar_square {v : E} (hv : v ≠ 0) (A : E →ₗ[ℝ] E)
    {t n : ℝ} (he : A v = t • v) (hc : A (A v) = n • v) : n = t^2 := by
  rw [he, map_smul, he, smul_smul] at hc
  have hz : (n-t*t) • v = 0 := by rw [sub_smul, hc, sub_self]
  have h := (smul_eq_zero.mp hz).resolve_right hv
  rw [sub_eq_zero.mp h, sq]

theorem real_line_square {v : E} (hv : v ≠ 0) (A : E →ₗ[ℝ] E)
    (simple : ∀ y : E, ∃ t : ℝ, y = t • v) {n : ℝ} (hc : A (A v) = n • v) :
    ∃ t : ℝ, n = t^2 := by
  obtain ⟨t,ht⟩ := simple (A v)
  exact ⟨t,scalar_square hv A ht hc⟩

omit [AddCommGroup E] [Module ℝ E] in
theorem reflection_composition {F : Type*} (P : F → E) (U : E → F) (R : E → F)
    (S : F → E) (hi : ∀ x, P (R x) = x) (he : ∀ y, S y = P (U (P y))) (x : E) :
    P (U (P (U x))) = S (U x) ∧ S (R x) = P (U x) := by
  simp [he, hi]
end Line

-- Twice the exponents in distance to a pole.
def pExp (n : ℤ) := |n+1|-1
def qExp (n : ℤ) := |n+2|-2

theorem p_regular_high (n : ℤ) (hn : -1 ≤ n) : pExp n = n := by
  unfold pExp
  simp only [abs_eq_max_neg]; omega

theorem p_regular_low (n : ℤ) (hn : n ≤ -2) : pExp n = -n-2 := by
  unfold pExp
  simp only [abs_eq_max_neg]; omega

theorem q_regular_high (n : ℤ) (hn : -1 ≤ n) : qExp n = n := by
  unfold qExp
  simp only [abs_eq_max_neg]; omega

theorem q_regular_low (n : ℤ) (hn : n ≤ -2) : qExp n = -n-4 := by
  unfold qExp
  simp only [abs_eq_max_neg]; omega

theorem ladder_input (n : ℤ) : pExp n + n + 2 = 2*max 0 (n+1) := by
  unfold pExp
  simp only [abs_eq_max_neg]; omega

theorem ladder_output (n : ℤ) :
    2*max 0 (max 0 (n+1)-3) - n = qExp (-n) := by
  unfold qExp
  simp only [abs_eq_max_neg]; omega

theorem recovery_easy (n : ℤ) (hn : n ≤ 1) : pExp (-n) = qExp (-n) := by
  unfold pExp qExp
  simp only [abs_eq_max_neg]; omega

theorem recovery_gain (n : ℤ) (hn : 2 ≤ n) : pExp (-n) = qExp (-n)+2 := by
  unfold pExp qExp
  simp only [abs_eq_max_neg]; omega

theorem indicial_cancellation (n : ℤ) (hn : 2 ≤ n) : qExp (-n) + 4 - n = 0 := by
  unfold qExp
  simp only [abs_eq_max_neg]; omega

theorem indicial_gap (n : ℤ) : 1 ≤ |2*n+3| := by simp only [abs_eq_max_neg]; omega

-- A precise interface to the analytic argument in PROOF.md.
structure SpectralLine (n : ℝ) (E : Type*) [AddCommGroup E] [Module ℝ E] where
  vector : E
  nonzero : vector ≠ 0
  simple : ∀ y : E, ∃ t : ℝ, y = t • vector
  reflected : E →ₗ[ℝ] E
  compose : reflected (reflected vector) = n • vector

variable {E : Type*} [AddCommGroup E] [Module ℝ E] {Q l a w m r n : ℝ}

theorem spectral_N_nonnegative (L : SpectralLine n E) : 0 ≤ n := by
  obtain ⟨t,h⟩ := real_line_square L.nonzero L.reflected L.simple L.compose
  rw [h]
  exact sq_nonneg _

theorem c_lower (L : SpectralLine (N Q l (a*w) m) E) : 2*Q^2*w^2 ≤ fluxC Q l a w m := by
  unfold fluxC
  linarith [spectral_N_nonnegative L]

theorem c_strict (L : SpectralLine (N Q l (a*w) m) E) (hq : Q ≠ 0) (hw : w ≠ 0) :
    0 < fluxC Q l a w m :=
  lt_of_lt_of_le (by positivity) (c_lower L)

theorem exterior_det_negative (L : SpectralLine (N Q l (a*w) m) E)
    (ha : a^2+Q^2<1) (hq : Q ≠ 0) (hw : w ≠ 0) (hr : horizon a Q < r) :
    physicalDet Q l a w m r < 0 := by
  have hd := delta_positive (subext_sq ha) (subext_sqrt ha).le hr
  have hc := c_strict L hq hw
  rw [← neg_pos, all_m_determinant hq (charge_gap ha).ne']
  positivity

theorem det_horizon (ha : a^2+Q^2<1) (hq : Q ≠ 0) (l w m : ℝ) :
    physicalDet Q l a w m (horizon a Q) = 0 := by
  apply neg_eq_zero.mp
  rw [all_m_determinant hq (charge_gap ha).ne']
  unfold horizon
  rw [delta_horizon (subext_sq ha)]
  ring

theorem spectral_bound_sharp (Q l a w m : ℝ) :
    fluxC Q l a w m = 2*Q^2*w^2 ↔ N Q l (a*w) m = 0 := by
  unfold fluxC
  constructor <;> intro h <;> linarith

theorem spin_parameter (Q y : ℝ) (hq : Q ≠ 0) :
    (3/(2*Q)+Q*y)^2-(3/(2*Q))^2 = 3*y+Q^2*y^2 := by
  field_simp
  ring

theorem spin_two_expansion (e z m w : ℝ) :
    e^2*(e+2)^2-8*e*((z^2-m*z)*(5*e+6)-12*z^2)+144*(z^2-m*z)^2+144*w^2 =
    e^4+4*e^3+(4-40*z^2+40*m*z)*e^2+48*(z^2+m*z)*e+
      144*z^2*(z-m)^2+144*w^2 := by ring

theorem spin_one_expansion (e z m : ℝ) :
    (e+2)^2-4*(z^2-m*z) = e^2+4*e+4-4*z^2+4*m*z := by ring

theorem incoming_sign (ha : a^2+Q^2<1) (hw : 0 < w) : 0 < 8*(1-Q^2)*w^3 := by
  have := charge_gap ha
  positivity

theorem outgoing_sign (L : SpectralLine (N Q l (a*w) m) E)
    (ha : a^2+Q^2<1) (hq : Q ≠ 0) (hw : 0 < w) :
    0 < (1-Q^2)*fluxC Q l a w m/(Q^2*w^3) := by
  have := charge_gap ha
  have := c_strict L hq hw.ne'
  positivity

theorem infinity_product (D Q w c : ℝ) (hq : Q ≠ 0) (hw : w ≠ 0) :
    (-8*D*w^3)*(D*c/(Q^2*w^3)) = -8*c*(D/Q)^2 := by
  field_simp

theorem asymptotic_wedge (Q : ℝ) (hq : Q ≠ 0) : 1/Q-Q = (1-Q^2)/Q := by
  field_simp

theorem flux_balance (incoming outgoing v k tau : ℝ) (hk : 0 < k) (ht : 0 < tau)
    (hl : incoming = 8*v*(k+v^2)*tau+outgoing) :
    incoming < outgoing ↔ v < 0 := by
  have hh : 0 < 8*(k+v^2)*tau := by positivity
  have eq : incoming-outgoing = 8*(k+v^2)*tau*v := by rw [hl]; ring
  rw [← sub_neg,eq]
  conv_lhs => rhs; rw [← mul_zero (8*(k+v^2)*tau)]
  exact mul_lt_mul_iff_right₀ hh

theorem flux_synchronous (incoming outgoing v k tau : ℝ) (hv : v = 0)
    (hl : incoming = 8*v*(k+v^2)*tau+outgoing) : incoming = outgoing := by
  simpa [hv] using hl

theorem super_amplifies (ha : a^2+Q^2<1) (w m incoming outgoing tau : ℝ) (ht : 0 < tau)
    (hl : incoming = 8*moment a m w (horizon a Q)*
      (1-a^2-Q^2+(moment a m w (horizon a Q))^2)*tau+outgoing) :
    incoming < outgoing ↔ w < m*freq a Q :=
  (flux_balance _ _ _ _ _ (by linarith) ht hl).trans (horizon_sign ha m w)

end
end KN
