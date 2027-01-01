import MB
open Real Set
namespace Orbit
noncomputable section

def W (r u d M D j E : ℝ) :=
  (r^2-u^2+d)*(r^2-u^2+d+4*M*r+4*D*u+d*(E-2)+4*j^2)-4*j^2*(r-1)^2

def X (r u d M D P : ℝ) := r^2-u^2+d+2*M*r+2*D*u+d*P/2

theorem nut_zero (u d M D j E : ℝ) (hu : u^2 = d+1) : W 1 u d M D j E = 0 := by
  unfold W; rw [hu]; ring

theorem nut_sign (u d M D P : ℝ) (hu : u^2 = d+1) (hm : 0 < M)
    (h : ∀ r : ℝ, 1 < r → 0 < (X r u d M D P)^2) :
    0 ≤ 2*M+2*D*u+d*P/2 := by
  by_contra! hneg
  let L := 2*D*u+d*P/2
  let R := |L|+2
  have hr : 1 < R := by unfold R; linarith [abs_nonneg L]
  have h1 : X 1 u d M D P < 0 := by unfold X; linarith
  have h2 : 0 < X R u d M D P := by
    have hh : -R+2 ≤ L := by unfold R; linarith [neg_le_abs L]
    unfold L at hh
    unfold X; nlinarith
  have hc : ContinuousOn (fun r => X r u d M D P) (Icc 1 R) := by unfold X; fun_prop
  obtain ⟨r, hr', he⟩ := intermediate_value_Icc hr.le hc (show (0:ℝ) ∈ Icc _ _ from ⟨h1.le,h2.le⟩)
  have ht : 1 < r := lt_of_le_of_ne hr'.1 (by intro eq; subst r; exact h1.ne he)
  have := h r ht
  change X r u d M D P = 0 at he
  rw [he] at this; norm_num at this

theorem nut_pair (p d M D P : ℝ) (hp : 1 ≤ p)
    (hl : 0 ≤ 2*M+2*D*(-p)+d*P/2) (hr : 0 ≤ 2*M+2*D*p+d*P/2) :
    4*|D| ≤ 4*M+d*P := by
  rcases le_total 0 D with h|h
  · rw [abs_of_nonneg h]; nlinarith
  · rw [abs_of_nonpos h]; nlinarith

theorem normalized_dipole (w T C S M D d : ℝ) (hT : 0 < T)
    (hm : 2*w*M = S) (hd : D^2 = M^2+d*C/(4*T)-(d*w/(4*T))^2)
    (ht : S^2+C^2 = 1) :
    (2*w*D)^2+(C-d/2*(w^2/T))^2 = 1 := by
  rw [← hm] at ht
  rw [← ht, mul_pow (2*w) D, hd]; field_simp; ring

theorem slack (z C l : ℝ) (hz : z^2+(C-l)^2 = 1) : l ≤ 1+C := by
  nlinarith [sq_nonneg z]

theorem dipole_gap (s c l z t : ℝ) (ht : t*(1+c) = s) (hu : s^2+c^2 = 1)
    (hz : z^2+(c-l)^2 = 1) (hc : 0 < 1+c) (hl : 0 < l) :
    s-l*t ≤ |z| := by
  have he : z^2-(s-l*t)^2 = 2*l*(1+c-l)/(1+c) := by
    have ht2 : t^2*(1+c) = 1-c := by
      apply mul_right_cancel₀ hc.ne'
      calc t^2*(1+c)*(1+c) = (t*(1+c))^2 := by ring
           _ = _ := by rw [ht]; nlinarith
    rw [eq_div_iff hc.ne']
    linear_combination (1+c)*hz + (1-c)*hu + (2*l*s)*ht - (l^2)*ht2 + (2*l-2)*hu
  have hle : 0 ≤ 1+c-l := sub_nonneg.mpr (slack z c l hz)
  apply le_of_sq_le_sq _ (abs_nonneg z)
  rw [sq_abs]
  exact sub_nonneg.mp (he.symm ▸ (by positivity : 0 ≤ 2*l*(1+c-l)/(1+c)))

theorem nut_lift (w T d M D P t : ℝ) (hw : 0 < w) (hT : 0 < T) (hd : 0 < d)
    (hn : 4*|D| ≤ 4*M+d*P) (hz : 2*w*M-d/2*(w^2/T)*t ≤ |2*w*D|) :
    0 ≤ T*P+w*t := by
  rw [abs_mul, abs_of_pos (by positivity : 0 < 2*w)] at hz
  have h := mul_le_mul_of_nonneg_left hn hw.le
  have h' : 0 ≤ d*w/2*(T*P+w*t)/T := by
    rw [show d*w/2*(T*P+w*t)/T = d*w*P/2+d/2*(w^2/T)*t by field_simp]
    linarith
  have ht : 0 ≤ d*w/2*(T*P+w*t) := by simpa using (le_div_iff₀ hT).mp h'
  exact nonneg_of_mul_nonneg_right ht (by positivity)

theorem half_ratio (v : ℝ) (hv : 0 < 1+cos v) :
    sin v/(1+cos v)*cos (v/2) = sin (v/2) := by
  rw [div_mul_eq_mul_div, div_eq_iff hv.ne']
  have s := sin_two_mul (v/2)
  have c := cos_two_mul (v/2)
  rw [show 2*(v/2) = v by ring] at s c
  rw [s,c]; ring

theorem sector (v : ℝ) (hv : v < 4*π) (hs : 0 < sin v) (hc : 0 < cos (v/2)) :
    v < π := by
  by_contra! h
  by_cases hh : v ≤ 3*π
  · exact (not_lt.mpr (cos_nonpos_of_pi_div_two_le_of_le (by linarith) (by linarith))) hc
  · have hh' : 0 < sin (v-3*π) := sin_pos_of_pos_of_lt_pi (by linarith) (by linarith)
    rw [show v-3*π = v-2*π-π by ring, sin_sub_pi, sin_sub_two_pi] at hh'
    linarith

theorem angular_sector (a b c d w V : ℝ) (hab : b ≤ a) (hbc : c ≤ b) (hcd : d ≤ c)
    (hd : 0 < d) (ha : a < π) (hs : 0 < sin (a+d+b+c))
    (hc : 0 < 1+cos (a+d+b+c))
    (hw : w = sin (a+d)*(sin b*sin c)+sin (b+c)*(sin a*sin d))
    (hV : V = cos (a+d)*(sin b*sin c)+cos (b+c)*(sin a*sin d))
    (hn : 0 ≤ V + w*(sin (a+d+b+c)/(1+cos (a+d+b+c)))) :
    a+d+b+c < π := by
  have h := MB.nut_identity a d b c
  rw [← hw, ← hV] at h
  have h1 := MB.order_cos a b c d hab hbc hcd hd ha
  have h2 : 0 < sin a*sin d+sin b*sin c := by
    have := sin_pos_of_pos_of_lt_pi (by linarith : 0 < a) ha
    have := sin_pos_of_pos_of_lt_pi hd (by linarith)
    have := sin_pos_of_pos_of_lt_pi (by linarith : 0 < b) (by linarith)
    have := sin_pos_of_pos_of_lt_pi (by linarith : 0 < c) (by linarith)
    positivity
  apply sector _ (by linarith) hs
  have hp := mul_pos h1 h2
  rw [← h, ← half_ratio _ hc, ← mul_assoc, ← add_mul] at hp
  exact pos_of_mul_pos_right hp hn

theorem field_spin (p d w T M S : ℝ) (hw : 0 < w) (hT : 0 < T) (hM : 0 < M)
    (he : S = 2*w*M) (hd : d = p^2-1) :
    (p*d*w/(4*T))/M^2 = p*(p^2-1)*w^3/(T*S^2) := by
  rw [he, hd]; field_simp; ring

/-- Sorted endpoint data and the two asymptotic moments suffice. -/
theorem classified (a b c d p w T P M D : ℝ)
    (hab : b ≤ a) (hbc : c ≤ b) (hcd : d ≤ c) (hd : 0 < d) (ha : a < π)
    (hp : 2 ≤ p) (hw : 0 < w) (ht : 0 < T) (hm : 0 < M)
    (hT : T = sin a*sin d*(sin b*sin c))
    (hw' : w = sin (a+d)*(sin b*sin c)+sin (b+c)*(sin a*sin d))
    (hP : T*P = cos (a+d)*(sin b*sin c)+cos (b+c)*(sin a*sin d))
    (hM : 2*w*M = sin (a+d+b+c))
    (hD : D^2 = M^2+(p^2-1)*cos (a+d+b+c)/(4*T)-((p^2-1)*w/(4*T))^2)
    (hn : 4*|D| ≤ 4*M+(p^2-1)*P) :
    (p*(p^2-1)*w/(4*T))/M^2 ≤ p/(p+√(p^2-1)) ∧ p/(p+√(p^2-1)) ≤ 4-2*√3 := by
  have hg : 0 < p^2-1 := by nlinarith
  have hz := normalized_dipole _ _ _ _ _ _ _ ht hM hD (sin_sq_add_cos_sq _)
  have hl : 0 < (p^2-1)/2*(w^2/T) := by positivity
  have sl := slack _ _ _ hz
  have hc := hl.trans_le sl
  have hgap := dipole_gap _ _ _ _ (sin (a+d+b+c)/(1+cos (a+d+b+c)))
    (div_mul_cancel₀ _ hc.ne') (sin_sq_add_cos_sq _) hz hc hl
  have hs : 0 < sin (a+d+b+c) := hM ▸ (by positivity : 0 < 2*w*M)
  rw [← hM] at hgap
  have hlift := nut_lift _ _ _ _ _ _ _ hw ht hg hn hgap
  rw [hM] at hlift
  have hsec := angular_sector _ _ _ _ _ _ hab hbc hcd hd ha hs hc hw' hP hlift
  rw [field_spin p _ w T M _ hw ht hm hM.symm rfl]
  exact ⟨MB.spin_ceiling a d b c _ _ _ (by linarith) hd (by linarith) (by linarith)
      hsec (by linarith) hT hw' hw sl, MB.ceiling_antitone p hp⟩

end
end Orbit
