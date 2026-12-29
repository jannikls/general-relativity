module

public import NoHair.Moments

@[expose] public section
noncomputable section
namespace NoHair.Geometry
open Complex

/-- Plebański–Demiański coordinates, z = c(r-ip)/(1-brp). -/
def pdZ (c : ℂ) (b r p : ℝ) : ℂ := c*(r-I*p)/(1-(b:ℂ)*r*p)

theorem pd_radial (c : ℂ) (b r p : ℝ) (hl : 1-(b:ℂ)*r*p ≠ 0) :
    HasDerivAt (fun t : ℝ => pdZ c b t p)
      (c*(1-I*b*(p:ℂ)^2)/(1-(b:ℂ)*r*p)^2) r := by
  have du : HasDerivAt (fun x : ℝ => (x : ℂ)) 1 r := by
    simpa using (hasDerivAt_id' r).ofReal_comp
  have dh := ((du.sub_const (I*p)).const_mul c).fun_div
    (((du.const_mul (b:ℂ)).mul_const (p:ℂ)).const_sub 1) hl
  convert dh using 1
  · rfl
  ring

theorem pd_angular (c : ℂ) (b r p : ℝ) (hl : 1-(b:ℂ)*r*p ≠ 0) :
    HasDerivAt (fun t : ℝ => pdZ c b r t)
      (c*(-I+b*(r:ℂ)^2)/(1-(b:ℂ)*r*p)^2) p := by
  have du : HasDerivAt (fun x : ℝ => (x : ℂ)) 1 p := by
    simpa using (hasDerivAt_id' p).ofReal_comp
  have dh := (((du.const_mul I).const_sub (r:ℂ)).const_mul c).fun_div
    ((du.const_mul ((b:ℂ)*r)).const_sub 1) hl
  convert dh using 1
  · rfl
  ring

/-- On the orbit plane, the dr and dp components of i_ξ U = dz determine
the two coefficients of ξ uniquely. The conformal denominator is retained. -/
theorem pd_coefficients (A B c : ℂ) (b r p : ℝ)
    (hl : 1-(b:ℂ)*r*p ≠ 0) (hs : 0 < r^2+p^2) :
    ((A+(p:ℂ)^2*B)/(1-(b:ℂ)*r*p)^2 = deriv (fun t => pdZ c b t p) r ∧
     I*((r:ℂ)^2*B-A)/(1-(b:ℂ)*r*p)^2 = deriv (fun t => pdZ c b r t) p) ↔
      A = c ∧ B = -I*b*c := by
  rw [(pd_radial c b r p hl).deriv, (pd_angular c b r p hl).deriv,
    div_left_inj₀ (pow_ne_zero 2 hl), div_left_inj₀ (pow_ne_zero 2 hl)]
  constructor
  · rintro ⟨hr, hp⟩
    have H : (r:ℂ)^2+(p:ℂ)^2 ≠ 0 := by exact_mod_cast hs.ne'
    have hB : B = -I*b*c := by
      apply mul_left_cancel₀ (mul_ne_zero I_ne_zero H)
      linear_combination (norm := (ring_nf; rw [I_sq]; ring)) I*hr + hp
    rw [hB] at hr
    exact ⟨by linear_combination hr,hB⟩
  · rintro ⟨rfl,rfl⟩
    constructor
    · ring
    · ring_nf
      rw [I_sq]
      ring

/-- The selected branch has positive real part, as at c=1. The branch
restriction matters because even a positive real number has non-real cube roots. -/
theorem pd_reality {M M₀ b n : ℝ} {c : ℂ} (hm : 0 < M) (hm₀ : 0 < M₀) (hc : 0 < c.re)
    (hcube : c^3 = (M₀:ℂ)/(M+I*n)) :
    (c.im = 0 ∧ (-I*b*c).im = 0) ↔ (b = 0 ∧ n = 0) := by
  have hn : (M:ℂ)+I*n ≠ 0 := by
    intro e
    have h := congrArg Complex.re e
    simp at h
    exact hm.ne' h
  have he := (eq_div_iff hn).mp hcube
  constructor
  · rintro ⟨hi,hb⟩
    have h := congrArg Complex.im he
    simp [pow_succ, hi, hc.ne'] at h
    simp [hc.ne'] at hb
    exact ⟨hb,h⟩
  · rintro ⟨rfl,rfl⟩
    have hr := congrArg Complex.re he
    have hi := congrArg Complex.im he
    simp [pow_succ, hm.ne'] at hr hi
    have him : c.im*(3*c.re^2-c.im^2) = 0 := by
      linear_combination hi
    have hnz : 3*c.re^2-c.im^2 ≠ 0 := by
      intro hz
      have hneg : ((c.re*c.re-c.im*c.im)*c.re -
          (c.re*c.im+c.im*c.re)*c.im) = -8*c.re^3 := by
        linear_combination 3*c.re*hz
      rw [hneg] at hr
      have hlt : -8*c.re^3*M < 0 :=
        mul_neg_of_neg_of_pos (mul_neg_of_neg_of_pos (by norm_num) (by positivity)) hm
      linarith
    exact ⟨(mul_eq_zero.mp him).resolve_right hnz, by simp⟩

/-- Exact criterion using the derivative equations, without specifying
either Killing coefficient in advance. Both NUT sign conventions are covered. -/
theorem pd_criterion {A B c : ℂ} {M M₀ b n r p : ℝ}
    (hm : 0 < M) (hm₀ : 0 < M₀) (hc : 0 < c.re)
    (hcube : c^3 = (M₀:ℂ)/(M+I*n) ∨ c^3 = (M₀:ℂ)/(M-I*n))
    (hl : 1-(b:ℂ)*r*p ≠ 0) (hs : 0 < r^2+p^2)
    (hr : (A+(p:ℂ)^2*B)/(1-(b:ℂ)*r*p)^2 = deriv (fun t => pdZ c b t p) r)
    (hp : I*((r:ℂ)^2*B-A)/(1-(b:ℂ)*r*p)^2 = deriv (fun t => pdZ c b r t) p) :
    (A.im = 0 ∧ B.im = 0) ↔ (b = 0 ∧ n = 0) := by
  obtain ⟨ha,hb⟩ := (pd_coefficients A B c b r p hl hs).mp ⟨hr,hp⟩
  rw [ha,hb]
  rcases hcube with H | H
  · exact pd_reality hm hm₀ hc H
  · have H' : c^3 = (M₀:ℂ)/(M+I*(-n:ℝ)) := by simpa [sub_eq_add_neg] using H
    simpa using pd_reality (b := b) hm hm₀ hc H'

end NoHair.Geometry
