module
public import ModeBounds.Bridge

/-!
Odd axial current. V and W are the real and imaginary parts of W₂,
while u and v are the real and imaginary parts of W₁.
-/
@[expose] public section
namespace ModeBounds

open Set

theorem transport_exclusion {s : ℂ} (hs : HalfPlane s) {l : ℕ} (hl : 1 ≤ l) (j : ℕ) :
    s ≠ -(l:ℂ)/2 - j := by
  intro e
  have h : (1:ℝ) ≤ l := by exact_mod_cast hl
  have h' : (0:ℝ) ≤ j := Nat.cast_nonneg _
  unfold HalfPlane at hs
  rw [e] at hs
  norm_num [Complex.div_re] at hs
  linarith

theorem axial_sign {s : ℂ} (hs : HalfPlane s) {x D D' p f ε : ℝ}
    (hx : 0 < x)
    (bound : 3*x*D' + 2002/1000*x + D*x*(p+2*f) + D*ε < 0) :
    2 - 2*s.re + 3*D' - D*(-p-2*f-ε/x) < 0 := by
  unfold HalfPlane at hs
  apply (mul_lt_mul_iff_right₀ hx).mp
  rw [mul_zero]
  have eq : x*(2 - 2*s.re + 3*D' - D*(-p-2*f-ε/x)) =
      3*x*D' + 2002/1000*x + D*x*(p+2*f) + D*ε - 2*x*(s.re+1/1000) := by
    field_simp
    ring
  rw [eq]
  exact sub_neg.mpr (bound.trans_le
    (mul_nonneg (by positivity) (by linarith)))

noncomputable def axialFlux (w P D u v V W : ℝ → ℝ) (x : ℝ) : ℝ :=
  w x * (P x * ((u x)^2+(v x)^2) - D x * ((V x)^2+(W x)^2))

theorem square_deriv {f : ℝ → ℝ} {a x : ℝ}
    (h : HasDerivWithinAt f a (Ici x) x) :
    HasDerivWithinAt (fun t ↦ (f t)^2) (2*f x*a) (Ici x) x := by
  convert h.mul h using 1
  · funext t; simp [sq]
  · ring

theorem axial_current {w P D u v V W : ℝ → ℝ} {x f p D' V' W' ε : ℝ} {s : ℂ}
    (hw : HasDerivWithinAt w ((-p-2*f-ε/x)*w x) (Ici x) x)
    (hp : HasDerivWithinAt P (p*P x) (Ici x) x)
    (hd : HasDerivWithinAt D D' (Ici x) x)
    (hu : HasDerivWithinAt u (f*u x+V x) (Ici x) x)
    (hv : HasDerivWithinAt v (f*v x+W x) (Ici x) x)
    (hV : HasDerivWithinAt V V' (Ici x) x)
    (hW : HasDerivWithinAt W W' (Ici x) x)
    (eqV : D x * V' = (s.re-1-2*D')*V x - s.im*W x + P x*u x)
    (eqW : D x * W' = (s.re-1-2*D')*W x + s.im*V x + P x*v x) :
    HasDerivWithinAt (axialFlux w P D u v V W)
      (w x * (-(ε/x)*P x*((u x)^2+(v x)^2) +
      (2 - 2*s.re + 3*D' - D x*(-p-2*f-ε/x))*((V x)^2+(W x)^2))) (Ici x) x := by
  have h := hw.mul ((hp.mul ((square_deriv hu).add (square_deriv hv))).sub
    (hd.mul ((square_deriv hV).add (square_deriv hW))))
  convert h using 1
  · rfl
  · simp only [Pi.mul_apply, Pi.sub_apply, Pi.add_apply]
    linear_combination 2*w x*V x*eqV + 2*w x*W x*eqW

structure AxialFields where
  w : ℝ → ℝ
  P : ℝ → ℝ
  D : ℝ → ℝ
  u : ℝ → ℝ
  v : ℝ → ℝ
  V : ℝ → ℝ
  W : ℝ → ℝ
  ε : ℝ

noncomputable def AxialFields.J (a : AxialFields) : ℝ → ℝ :=
  axialFlux a.w a.P a.D a.u a.v a.V a.W

structure AxialData (a : AxialFields) (s : ℂ) : Prop where
  cont : ContinuousOn a.J (Icc 0 1)
  center : a.J 0 = 0
  flat : HasDerivWithinAt a.J 0 (Ici 0) 0
  cone : a.D 1 = 0
  weight : ∀ x ∈ Ioc 0 1, 0 < a.w x
  potential : ∀ x ∈ Ioc 0 1, 0 < a.P x
  eps : 0 < a.ε
  ode : ∀ x ∈ Ioo 0 1, ∃ f p D' V' W' : ℝ,
    HasDerivWithinAt a.w ((-p-2*f-a.ε/x)*a.w x) (Ici x) x ∧
    HasDerivWithinAt a.P (p*a.P x) (Ici x) x ∧
    HasDerivWithinAt a.D D' (Ici x) x ∧
    HasDerivWithinAt a.u (f*a.u x+a.V x) (Ici x) x ∧
    HasDerivWithinAt a.v (f*a.v x+a.W x) (Ici x) x ∧
    HasDerivWithinAt a.V V' (Ici x) x ∧
    HasDerivWithinAt a.W W' (Ici x) x ∧
    a.D x * V' = (s.re-1-2*D')*a.V x - s.im*a.W x + a.P x*a.u x ∧
    a.D x * W' = (s.re-1-2*D')*a.W x + s.im*a.V x + a.P x*a.v x ∧
    3*x*D' + 2002/1000*x + a.D x*x*(p+2*f) + a.D x*a.ε < 0

theorem axial_rigidity {s : ℂ} (hs : HalfPlane s) {a : AxialFields} (h : AxialData a s) :
    ∀ x ∈ Ioo 0 1, a.u x = 0 ∧ a.v x = 0 ∧ a.V x = 0 ∧ a.W x = 0 := by
  let d x := derivWithin a.J (Ici x) x
  have h1 : 0 ≤ a.J 1 := by
    rw [AxialFields.J, axialFlux, h.cone, zero_mul, sub_zero]
    have hw := h.weight _ (right_mem_Ioc.mpr zero_lt_one)
    have hp := h.potential _ (right_mem_Ioc.mpr zero_lt_one)
    positivity
  have H : ∀ x ∈ Ioo 0 1, HasDerivWithinAt a.J (d x) (Ici x) x ∧
      d x ≤ 0 ∧ (d x = 0 → a.u x = 0 ∧ a.v x = 0 ∧ a.V x = 0 ∧ a.W x = 0) := by
    intro x hx
    obtain ⟨f,p,D',V',W',hw,hp,hd,hu,hv,hV,hW,eqV,eqW,bound⟩ := h.ode x hx
    have hc := axial_current hw hp hd hu hv hV hW eqV eqW
    have he := hc.derivWithin (uniqueDiffOn_Ici x x le_rfl)
    have hneg := axial_sign hs hx.1 bound
    have hpos := h.weight _ (Ioo_subset_Ioc_self hx)
    have hp' := h.potential _ (Ioo_subset_Ioc_self hx)
    have heps := div_pos h.eps hx.1
    unfold d AxialFields.J
    rw [he]
    refine ⟨hc, ?_, ?_⟩
    · exact mul_nonpos_of_nonneg_of_nonpos hpos.le (add_nonpos
        (mul_nonpos_of_nonpos_of_nonneg (mul_nonpos_of_nonpos_of_nonneg
          (neg_nonpos.mpr heps.le) hp'.le) (by positivity))
        (mul_nonpos_of_nonpos_of_nonneg hneg.le (by positivity)))
    intro hzero
    have eh := (mul_eq_zero.mp hzero).resolve_left hpos.ne'
    have hleft := mul_neg_of_neg_of_pos (neg_lt_zero.mpr heps) hp'
    have hsq : (a.u x)^2+(a.v x)^2 = 0 ∧ (a.V x)^2+(a.W x)^2 = 0 := by
      have u := mul_nonpos_of_nonpos_of_nonneg hleft.le
        (add_nonneg (sq_nonneg (a.u x)) (sq_nonneg (a.v x)))
      have v := mul_nonpos_of_nonpos_of_nonneg hneg.le
        (add_nonneg (sq_nonneg (a.V x)) (sq_nonneg (a.W x)))
      constructor
      · exact (mul_eq_zero.mp (le_antisymm u (by linarith))).resolve_left hleft.ne
      · exact (mul_eq_zero.mp (le_antisymm v (by linarith))).resolve_left hneg.ne
    rcases hsq with ⟨h0,h1⟩
    have hz : ∀ X Y : ℝ, X^2 + Y^2 = 0 → X = 0 ∧ Y = 0 := by
      intro X Y e
      exact ⟨sq_eq_zero_iff.mp (by linarith only [e, sq_nonneg X, sq_nonneg Y]),
        sq_eq_zero_iff.mp (by linarith only [e, sq_nonneg X, sq_nonneg Y])⟩
    exact ⟨(hz _ _ h0).1, (hz _ _ h0).2, hz _ _ h1⟩
  have h0 : d 0 = 0 := h.flat.derivWithin (uniqueDiffOn_Ici 0 0 le_rfl)
  have he : ∀ x ∈ Ico 0 1, HasDerivWithinAt a.J (d x) (Ici x) x ∧ d x ≤ 0 := by
    intro x hx
    rcases hx.1.eq_or_lt with he|hl
    · subst x
      rw [h0]
      exact ⟨h.flat, le_rfl⟩
    exact ⟨(H x ⟨hl, hx.2⟩).1, (H x ⟨hl, hx.2⟩).2.1⟩
  intro x hx
  exact (H x hx).2.2 (radial_rigidity h.cont (fun z hz ↦ (he z hz).1)
    (fun z hz ↦ (he z hz).2) h.center h1 x hx)


/-- A physical odd mode has a regular nonzero transported velocity
coefficient, or yields a nonzero reconstructed odd wave. At l=1 the
zero-circulation metric dipole is removed in this reduction. -/
def AxialReduction (A : ℕ → ℂ → Prop) : Prop :=
  ∀ l s, HalfPlane s → A l s → 1 ≤ l ∧
    ((∃ j : ℕ, s = -(l:ℂ)/2 - j) ∨ (2 ≤ l ∧
      ∃ a : AxialFields, AxialData a s ∧ ∃ x ∈ Ioo 0 1,
        ¬ (a.u x = 0 ∧ a.v x = 0 ∧ a.V x = 0 ∧ a.W x = 0)))

theorem axial_exclusion {A : ℕ → ℂ → Prop} (h : AxialReduction A) :
    ∀ l s, HalfPlane s → ¬ A l s := by
  intro l s hs hp
  obtain ⟨hl, ha⟩ := h l s hs hp
  rcases ha with ⟨j, hj⟩|⟨_, a, hd, x, hx, hn⟩
  · exact transport_exclusion hs hl j hj
  · exact hn (axial_rigidity hs hd x hx)

/-- The target statement as an implication from separate named
physical and arithmetic hypotheses. The cover is essential. -/
theorem full_spectrum {P A : ℕ → ℂ → Prop} {r : ℂ}
    (existsMode : P 0 r) (growth : 0 < r.re)
    (cover : ∀ l s, HalfPlane s → Covered P r l s) (axial : AxialReduction A) :
    (0 < r.re ∧ P 0 r) ∧
      ∀ l s, HalfPlane s → (P l s ↔ l = 0 ∧ s = r) ∧ ¬ A l s :=
  ⟨⟨growth, existsMode⟩, all_degrees existsMode cover (axial_exclusion axial)⟩

end ModeBounds
