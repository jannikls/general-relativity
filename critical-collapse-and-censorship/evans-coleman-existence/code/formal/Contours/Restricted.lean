module
public import Contours.Calibrated

/-! Conditional jet estimates under an imaginary-frequency bound.
The strain can be any Hermitian operator on finite-dimensional complex
coordinates. The numerical estimates of its norm and the remaining
product-rule losses are explicit hypotheses. -/
@[expose] public section
namespace Contours
open Matrix

variable {ι : Type*} [Fintype ι]

theorem frequency_piece (x y : ℂ) (ω : ℝ) :
    ‖x + Complex.I * ω * y‖^2 = ‖x‖^2 + ω^2*‖y‖^2 - 2*ω*(star x*y).im := by
  simp [Complex.sq_norm, Complex.normSq_apply]
  ring

theorem hermitian_imaginary {A : Matrix ι ι ℂ} (ha : A.IsHermitian) (v : ι → ℂ) :
    (star (A *ᵥ v) ⬝ᵥ v).im = 0 := by
  have he : star (A *ᵥ v) ⬝ᵥ v = star (star (A *ᵥ v) ⬝ᵥ v) := by
    conv => lhs; rw [star_mulVec,ha.eq,← dotProduct_mulVec]
    exact star_dotProduct _ _
  have eq := congrArg Complex.im he
  rw [Complex.star_def,Complex.conj_im] at eq
  linarith

theorem frequency_square {A : Matrix ι ι ℂ} (ha : A.IsHermitian) (v : ι → ℂ) (ω : ℝ) :
    (∑ i, ‖(A *ᵥ v) i + Complex.I*ω*v i‖^2) =
      (∑ i, ‖(A *ᵥ v) i‖^2) + ω^2 * ∑ i, ‖v i‖^2 := by
  have h := hermitian_imaginary ha v
  simp only [dotProduct,Complex.im_sum,Pi.star_apply] at h
  simp only [frequency_piece, Finset.sum_sub_distrib, Finset.sum_add_distrib,
    ← Finset.mul_sum,h,mul_zero,sub_zero]

theorem frequency_bound {A : Matrix ι ι ℂ} (ha : A.IsHermitian) (v : ι → ℂ)
    {ω H K F Y : ℝ} (hf : 0 ≤ F) (ho : |ω| ≤ H) (hv : (∑ i, ‖v i‖^2) = F^2)
    (hu : (∑ i, ‖(A *ᵥ v) i‖^2) ≤ K^2*F^2)
    (hy : Y^2 = ∑ i, ‖(A *ᵥ v) i + Complex.I*ω*v i‖^2) :
    Y ≤ Real.sqrt (H^2+K^2)*F := by
  apply le_of_sq_le_sq _ (by positivity)
  have he := pow_le_pow_left₀ (abs_nonneg _) ho 2
  rw [sq_abs] at he
  rw [hy,frequency_square ha,hv,mul_pow,Real.sq_sqrt (by positivity)]
  linarith only [hu,mul_le_mul_of_nonneg_right he (sq_nonneg F)]

theorem restricted_loss {H K F Y R d P S V Ξ : ℝ}
    (hY : Y ≤ Real.sqrt (H^2+K^2)*F)
    (hF : F ≤ d*P) (hP : 0 ≤ P) (hR : 0 ≤ R)
    (hV : V ≤ Y + R*F + S*P)
    (hΞ : d*(Real.sqrt (H^2+K^2)+R)+S ≤ Ξ) :
    V ≤ Ξ*P := by
  linarith only [hV,hY,mul_le_mul_of_nonneg_left hF
    (add_nonneg (Real.sqrt_nonneg (H^2+K^2)) hR),mul_le_mul_of_nonneg_right hΞ hP]

theorem restricted_credit {t V Ξ P : ℝ} (ht : 0 ≤ t) (hV : 0 ≤ V) (h : V ≤ Ξ*P) :
    t*(V^2 - Ξ^2*P^2) ≤ 0 := by
  rw [← mul_pow]
  exact mul_nonpos_of_nonneg_of_nonpos ht (sub_nonpos.mpr (pow_le_pow_left₀ hV h 2))


noncomputable def spinLinear (L S r : ℝ) : ℝ := L - max r (S/L)*S
noncomputable def spinRoot (L S r : ℝ) : ℝ := Real.sqrt ((1-r^2)*(L^2-S^2))

theorem spin_linear_order {l L S r : ℝ} (hl : 0 < l) (hu : l ≤ L)
    (hs : 0 ≤ S) (hr : 0 ≤ r) :
    L*spinLinear l S r ≤ l*spinLinear L S r := by
  have he : max r (S/L) ≤ max r (S/l) :=
    max_le_max le_rfl (div_le_div_of_nonneg_left hs hl hu)
  have hw : 0 ≤ max r (S/L) := hr.trans (le_max_left _ _)
  have h := mul_le_mul hu he hw (hl.le.trans hu)
  unfold spinLinear
  linarith only [mul_le_mul_of_nonneg_right h hs]

theorem spin_root_order {l L S r : ℝ} (hl : 0 < l) (hu : l ≤ L)
    (hs : S^2 ≤ l^2) (hr : r^2 ≤ 1) :
    L*spinRoot l S r ≤ l*spinRoot L S r := by
  have hu' := pow_le_pow_left₀ hl.le hu 2
  unfold spinRoot
  apply le_of_sq_le_sq _ (by positivity)
  have h := sub_nonneg.mpr hr
  rw [mul_pow,mul_pow,Real.sq_sqrt (mul_nonneg h (sub_nonneg.mpr hs)),
    Real.sq_sqrt (mul_nonneg h (sub_nonneg.mpr (hs.trans hu')))]
  linarith only [mul_nonneg (mul_nonneg h (sub_nonneg.mpr hu')) (sq_nonneg S)]

theorem spin_either_order {l L S r : ℝ} (hl : 0 < l) (hu : l ≤ L)
    (hs : 0 ≤ S) (hr : 0 ≤ r) (hs' : S^2 ≤ l^2) (hr' : r^2 ≤ 1) :
    L * max (spinLinear l S r) (spinRoot l S r) ≤
      l * max (spinLinear L S r) (spinRoot L S r) := by
  rw [mul_max_of_nonneg _ _ (hl.le.trans hu),mul_max_of_nonneg _ _ hl.le]
  exact max_le_max (spin_linear_order hl hu hs hr) (spin_root_order hl hu hs' hr')

theorem order_ratios {l L d D R : ℝ} (hl : 0 < l) (hu : l ≤ L)
    (ha : 0 < d) (hb : L*d ≤ l*D) (hr : 0 ≤ R) :
    R/D ≤ R/d ∧ L*(R/D) ≤ l*(R/d) := by
  have h : d ≤ D := (mul_le_mul_iff_right₀ hl).mp
    ((mul_le_mul_of_nonneg_right hu ha.le).trans hb)
  refine ⟨div_le_div_of_nonneg_left hr ha h,?_⟩
  rw [← mul_div_assoc,← mul_div_assoc,div_le_div_iff₀ (ha.trans_le h) ha]
  linarith only [mul_le_mul_of_nonneg_right hb hr]

theorem order_strain {l L d D : ℝ} (hl : 0 < l) (hu : l ≤ L)
    (ha : 0 ≤ D) (hb : L*D ≤ l*d) (C K : ℝ) :
    D*Real.sqrt ((C*L)^2+K^2) ≤ d*Real.sqrt ((C*l)^2+K^2) := by
  have h : D ≤ d := (mul_le_mul_iff_right₀ hl).mp
    ((mul_le_mul_of_nonneg_right hu ha).trans hb)
  have hd := ha.trans h
  apply le_of_sq_le_sq _ (by positivity)
  have he := pow_le_pow_left₀ (mul_nonneg (hl.le.trans hu) ha) hb 2
  rw [mul_pow D,mul_pow d,Real.sq_sqrt (by positivity),Real.sq_sqrt (by positivity)]
  linarith only [mul_le_mul_of_nonneg_right he (sq_nonneg C),
    mul_le_mul_of_nonneg_right (pow_le_pow_left₀ ha h 2) (sq_nonneg K)]


theorem combined_credit {A : Matrix ι ι ℂ} (ha : A.IsHermitian) (v : ι → ℂ)
    {ω H K F Y R d P S V Ξ t : ℝ} (hf : 0 ≤ F) (ho : |ω| ≤ H)
    (hv : (∑ i, ‖v i‖^2) = F^2) (hu : (∑ i, ‖(A *ᵥ v) i‖^2) ≤ K^2*F^2)
    (hy : Y^2 = ∑ i, ‖(A *ᵥ v) i + Complex.I*ω*v i‖^2)
    (hF : F ≤ d*P) (hP : 0 ≤ P) (hR : 0 ≤ R)
    (hV : V ≤ Y + R*F + S*P) (hV' : 0 ≤ V)
    (hΞ : d*(Real.sqrt (H^2+K^2)+R)+S ≤ Ξ) (ht : 0 ≤ t) :
    t*(V^2 - Ξ^2*P^2) ≤ 0 :=
  restricted_credit ht hV' (restricted_loss (frequency_bound ha v hf ho hv hu hy)
    hF hP hR hV hΞ)

theorem euclidean_add (u v : ι → ℂ) {a b : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hu : (∑ i, ‖u i‖^2) ≤ a^2) (hv : (∑ i, ‖v i‖^2) ≤ b^2) :
    (∑ i, ‖u i + v i‖^2) ≤ (a+b)^2 := by
  have he := (Real.sum_mul_le_sqrt_mul_sqrt Finset.univ (fun i ↦ ‖u i‖) (fun i ↦ ‖v i‖)).trans
    (mul_le_mul (Real.sqrt_le_iff.mpr ⟨ha,hu⟩) (Real.sqrt_le_iff.mpr ⟨hb,hv⟩)
      (Real.sqrt_nonneg _) ha)
  have hc : ∀ i, ‖u i + v i‖^2 ≤ ‖u i‖^2 + ‖v i‖^2 + 2*(‖u i‖*‖v i‖) :=
    fun i ↦ by linarith only [pow_le_pow_left₀ (norm_nonneg _) (norm_add_le (u i) (v i)) 2]
  apply (Finset.sum_le_sum (fun i _ ↦ hc i)).trans
  rw [Finset.sum_add_distrib,Finset.sum_add_distrib,← Finset.mul_sum]
  linarith

theorem strain_sum {k : ℕ} (E : Fin k → Matrix ι ι ℂ) (v : ι → ℂ)
    {e F : ℝ} (he : 0 ≤ e) (hf : 0 ≤ F)
    (h : ∀ j, (∑ i, ‖(E j *ᵥ v) i‖^2) ≤ (e*F)^2) (s : Finset (Fin k)) :
    (∑ i, ‖((∑ j ∈ s, E j) *ᵥ v) i‖^2) ≤ ((s.card:ℝ)*(e*F))^2 := by
  induction s using Finset.induction_on with
  | empty => simp
  | @insert j s hj ih =>
    rw [Finset.sum_insert hj,add_mulVec,Finset.card_insert_of_notMem hj,Nat.cast_add,
      Nat.cast_one,add_comm (s.card:ℝ),add_mul,one_mul]
    exact euclidean_add _ _ (by positivity) (by positivity) (h j) ih


variable [DecidableEq ι]

theorem shifted_strain {k : ℕ} (E : Fin k → Matrix ι ι ℂ) (v : ι → ℂ)
    {e F : ℝ} (he : 0 ≤ e) (hf : 0 ≤ F) (hv : (∑ i, ‖v i‖^2) = F^2)
    (hE : ∀ j, (E j).IsHermitian)
    (h : ∀ j, (∑ i, ‖(E j *ᵥ v) i‖^2) ≤ (e*F)^2)
    {s : ℂ} (hs : ModeBounds.HalfPlane s) (hr : s.re < 8.9) :
    let A : Matrix ι ι ℂ := s.re • (1 : Matrix ι ι ℂ) + ∑ j, E j
    A.IsHermitian ∧ (∑ i, ‖(A *ᵥ v) i‖^2) ≤ (8.9+k*e)^2 * F^2 := by
  dsimp only
  constructor
  · apply Matrix.IsHermitian.add
    · exact Matrix.isHermitian_one.smul (star_trivial _)
    change (∑ j, E j)ᴴ = ∑ j, E j
    rw [conjTranspose_sum]
    exact Finset.sum_congr rfl fun j _ ↦ (hE j).eq
  have ht := strain_sum E v he hf h Finset.univ
  simp only [Finset.card_univ,Fintype.card_fin] at ht
  have hl : |s.re| ≤ 8.9 := by
    unfold ModeBounds.HalfPlane at hs
    exact abs_le.mpr ⟨by linarith,hr.le⟩
  have hu : (∑ i, ‖(s.re • v) i‖^2) ≤ (8.9*F)^2 := by
    simp only [Pi.smul_apply,norm_smul,Real.norm_eq_abs,mul_pow,← Finset.mul_sum,hv]
    exact mul_le_mul_of_nonneg_right (pow_le_pow_left₀ (abs_nonneg _) hl 2) (sq_nonneg F)
  rw [add_mulVec,smul_mulVec,one_mulVec,← mul_pow,add_mul,mul_assoc]
  exact euclidean_add _ _ (by positivity) (by positivity) hu ht

end Contours
