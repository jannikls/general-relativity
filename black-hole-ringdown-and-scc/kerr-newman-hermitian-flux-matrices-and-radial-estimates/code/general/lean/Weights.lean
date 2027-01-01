import Geometry
namespace KN
noncomputable section
set_option maxHeartbeats 1500000
-- R potential, b=gR', p=g', q=e', h free multiplier.
def Bulk (R b p q h : ℝ) : Prop :=
  0 < 2*p+h ∧ 0 < b-h*R ∧ q^2 < 4*(2*p+h)*(b-h*R)
def Form (A B q x y : ℝ) := A*x^2+B*y^2-q*x*y
def Opt (s b p : ℝ) := b/(2*s^2)-p
variable {R b p q h s A B : ℝ}

theorem completed_form (A B q x y : ℝ) :
    4*A*Form A B q x y = (2*A*x-q*y)^2+(4*A*B-q^2)*y^2 := by
  unfold Form
  ring

theorem form_positive (ha : 0 < A) (hd : q^2 < 4*A*B) {x y : ℝ} (hn : x ≠ 0 ∨ y ≠ 0) :
    0 < Form A B q x y := by
  apply pos_of_mul_pos_right _ (show 0 ≤ 4*A by positivity)
  rw [completed_form]
  rcases eq_or_ne y 0 with he | he
  · have hx := hn.resolve_right (not_not.mpr he)
    rw [he,mul_zero,sub_zero]
    simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, mul_zero, add_zero]
    positivity
  · have hp := sub_pos.mpr hd
    positivity

theorem bulk_form (good : Bulk R b p q h) {x y : ℝ} (hn : x ≠ 0 ∨ y ≠ 0) :
    0 < Form (2*p+h) (b-h*R) q x y :=
  form_positive good.1 good.2.2 hn

theorem form_criterion (good : ∀ x y, x ≠ 0 ∨ y ≠ 0 → 0 < Form A B q x y) :
    0 < A ∧ 0 < B ∧ q^2 < 4*A*B := by
  have ha : 0 < A := by simpa [Form] using good 1 0 (Or.inl one_ne_zero)
  have hb : 0 < B := by simpa [Form] using good 0 1 (Or.inr one_ne_zero)
  have he := good q (2*A) (Or.inr (by positivity))
  have hi := mul_pos (show 0 < 4*A by positivity) he
  rw [completed_form, mul_comm q, sub_self] at hi
  simp only [ne_eq, OfNat.ofNat_ne_zero, not_false_eq_true, zero_pow, zero_add] at hi
  exact ⟨ha,hb,sub_pos.mp (pos_of_mul_pos_left hi (sq_nonneg _))⟩

theorem allowed_deficit (s b p h : ℝ) :
    (2*p*s^2+b)^2-4*s^2*(2*p+h)*(b-h*s^2) = ((2*p+2*h)*s^2-b)^2 := by ring

theorem allowed_sum (s b p h : ℝ) :
    2*p*s^2+b = (2*p+h)*s^2+(b-h*s^2) := by ring

theorem allowed_bound (hs : 0 < s) (good : Bulk (s^2) b p q h) :
    |q| *s < 2*p*s^2+b := by
  obtain ⟨ha,hb,hc⟩ := good
  have hh : 0 < 2*p*s^2+b := by rw [allowed_sum s b p h]; positivity
  have lt : (|q| *s)^2 < (2*p*s^2+b)^2 := by
    rw [mul_pow,sq_abs]
    nlinarith only [mul_lt_mul_of_pos_right hc (sq_pos_of_pos hs),allowed_deficit s b p h,
      sq_nonneg ((2*p+2*h)*s^2-b)]
  nlinarith

theorem optimal_balance (hs : 0 < s) (b p : ℝ) :
    (2*p+Opt s b p)*s^2 = b-Opt s b p*s^2 := by
  unfold Opt
  field_simp
  ring

theorem allowed_converse (hs : 0 < s) (lt : |q| *s < 2*p*s^2+b) :
    Bulk (s^2) b p q (Opt s b p) := by
  have h0 : 0 ≤ |q| *s := by positivity
  have h1 := optimal_balance hs b p
  have h2 := allowed_sum s b p (Opt s b p)
  have hp : 0 < (2*p+Opt s b p)*s^2 := by linarith
  refine ⟨pos_of_mul_pos_left hp (sq_nonneg _),h1 ▸ hp,?_⟩
  have h3 := pow_lt_pow_left₀ lt h0 (by decide : (2:ℕ) ≠ 0)
  rw [mul_pow,sq_abs] at h3
  apply lt_of_mul_lt_mul_right _ (sq_nonneg s)
  have hz : (2*p+2*Opt s b p)*s^2-b = 0 := by linarith
  have h4 := allowed_deficit s b p (Opt s b p)
  rw [hz] at h4
  linarith

theorem allowed_iff (hs : 0 < s) :
    (∃ h, Bulk (s^2) b p q h) ↔ |q| *s < 2*p*s^2+b := by
  constructor
  · rintro ⟨v,hv⟩
    exact allowed_bound hs hv
  · exact fun lt => ⟨_,allowed_converse hs lt⟩

theorem allowed_monotone (hs : 0 < s) (good : Bulk (s^2) b p q h) :
    0 < 2*p*s+b/s-q := by
  have he := allowed_bound hs good
  have le := mul_le_mul_of_nonneg_right (le_abs_self q) hs.le
  have hx : (2*p*s+b/s-q)*s = 2*p*s^2+b-q*s := by field_simp
  apply pos_of_mul_pos_left _ hs.le
  linarith

theorem forbidden_free (hr : R < 0) (b p q : ℝ) : ∃ h, Bulk R b p q h := by
  let h := max (1-2*p) ((1+q^2-b)/(-R))
  have h1 : 1-2*p ≤ h := le_max_left _ _
  have h2 : (1+q^2-b)/(-R) ≤ h := le_max_right _ _
  have ha : 1 ≤ 2*p+h := by linarith
  have hb : 1+q^2 ≤ b-h*R := by linarith [(div_le_iff₀ (neg_pos.mpr hr)).mp h2]
  have hc : 0 < b-h*R := by nlinarith [sq_nonneg q]
  refine ⟨h,by linarith,hc,?_⟩
  nlinarith only [mul_le_mul_of_nonneg_right ha hc.le,hb,sq_nonneg q]

theorem turning_iff (b p q : ℝ) : (∃ h, Bulk 0 b p q h) ↔ 0 < b := by
  constructor
  · rintro ⟨h,good⟩
    simpa using good.2.1
  · intro hb
    refine ⟨1+q^2/b-2*p,?_⟩
    unfold Bulk
    rw [mul_zero,sub_zero]
    have hn : 0 ≤ q^2/b := by positivity
    refine ⟨by linarith,hb,?_⟩
    have eq := div_mul_cancel₀ (q^2) hb.ne'
    nlinarith [sq_nonneg q]

theorem tangent_fails (p q h : ℝ) : ¬ Bulk 0 0 p q h := by
  intro good
  exact lt_irrefl _ ((turning_iff 0 p q).mp ⟨h,good⟩)

theorem constant_side (hb : 0 < b) (hr : 0 ≤ R) :
    Bulk R b 0 0 (b/(2*(1+R))) := by
  have hd : 0 < 2*(1+R) := by positivity
  have hh : 0 < b/(2*(1+R)) := div_pos hb hd
  have he : b/(2*(1+R))*R < b := by
    rw [div_mul_eq_mul_div,div_lt_iff₀ hd]
    nlinarith [mul_nonneg hb.le hr]
  have hf := sub_pos.mpr he
  simp only [Bulk,mul_zero,zero_add,ne_eq, OfNat.ofNat_ne_zero,not_false_eq_true,zero_pow]
  exact ⟨hh,hf,by positivity⟩

theorem endpoint_contradiction {left right : ℝ} (hl : 0 ≤ left)
    (hr : right ≤ 0) (inc : left < right) : False := by linarith

theorem no_allowed_global (F : ℝ → ℝ) (inc : StrictMono F)
    (hl : 0 ≤ F 0) (hr : F 1 ≤ 0) : False :=
  endpoint_contradiction hl hr (inc zero_lt_one)

theorem switch_necessary {gL gR sL sR eL eR : ℝ}
    (hi : gL*sL < 0) (ho : 0 < gR*sR) (hl : eL ≤ 2*gL*sL) (hr : 2*gR*sR ≤ eR) :
    eL < 0 ∧ 0 < eR := by constructor <;> linarith

theorem constant_fails {gL gR sL sR e : ℝ}
    (hi : gL*sL < 0) (ho : 0 < gR*sR) (hl : e ≤ 2*gL*sL) (hr : 2*gR*sR ≤ e) :
    False := by
  obtain ⟨h1,h2⟩ := switch_necessary hi ho hl hr
  exact lt_asymm h1 h2

theorem switch_boundaries (c t : ℝ) (h1 : 1 < c) (h2 : t < c) :
    -2*c < 2*(-1)*t ∧ 2*(1:ℝ) < 2*c := by constructor <;> linarith

theorem positive_mix {A1 A2 B1 B2 q1 q2 t : ℝ}
    (h1 : ∀ x y, x ≠ 0 ∨ y ≠ 0 → 0 < Form A1 B1 q1 x y)
    (h2 : ∀ x y, x ≠ 0 ∨ y ≠ 0 → 0 < Form A2 B2 q2 x y)
    (ht : 0 ≤ t) (hu : t ≤ 1) {x y : ℝ} (hn : x ≠ 0 ∨ y ≠ 0) :
    0 < Form (t*A1+(1-t)*A2) (t*B1+(1-t)*B2) (t*q1+(1-t)*q2) x y := by
  have eq : Form (t*A1+(1-t)*A2) (t*B1+(1-t)*B2) (t*q1+(1-t)*q2) x y =
      t*Form A1 B1 q1 x y + (1-t)*Form A2 B2 q2 x y := by unfold Form; ring
  rw [eq]
  rcases ht.eq_or_lt with he|he
  · simpa [← he] using h2 x y hn
  · exact add_pos_of_pos_of_nonneg (mul_pos he (h1 x y hn))
      (mul_nonneg (sub_nonneg.mpr hu) (h2 x y hn).le)

theorem convex_bulk {f g t : ℝ} (hf : Bulk R b p q f) (hg : Bulk R b p q g)
    (ht : 0 ≤ t) (hu : t ≤ 1) : Bulk R b p q (t*f+(1-t)*g) := by
  have good := form_criterion (A := t*(2*p+f)+(1-t)*(2*p+g))
    (B := t*(b-f*R)+(1-t)*(b-g*R)) (q := t*q+(1-t)*q)
    (fun x y hn => positive_mix (fun _ _ h => bulk_form hf h)
      (fun _ _ h => bulk_form hg h) ht hu hn)
  rw [show t*(2*p+f)+(1-t)*(2*p+g) = 2*p+(t*f+(1-t)*g) by ring,
      show t*(b-f*R)+(1-t)*(b-g*R) = b-(t*f+(1-t)*g)*R by ring,
      show t*q+(1-t)*q=q by ring] at good
  exact good

end
end KN
