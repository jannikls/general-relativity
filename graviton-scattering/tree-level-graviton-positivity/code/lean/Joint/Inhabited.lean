import Joint.Realize
import Joint.Example
noncomputable section
namespace QG.Wit
open MeasureTheory Set
set_option linter.concreteInstances false
set_option maxHeartbeats 1500000
attribute [local instance] waves
variable {l : List Site} {N : ℕ}

theorem scaled (H : Fits l N) {g : ℝ → ℝ} (hm : Measurable g) (hi : Integrable g ν) :
    Mean (μ l) (fun a => g a.x) (2 * ∫ x, g x ∂ν) := by
  have hd : 0 < (evalI l ones : ℝ) := by exact_mod_cast H.mass
  have r := realization H ones hm hi
  rw [← mul_assoc, div_mul_cancel₀ _ hd.ne'] at r
  rw [show prod ones g = fun a => g a.x by funext a; simp [prod,ones]] at r
  exact r

theorem hasOne (H : Fits l N) : Mean (μ l) mass 1 := by
  have r := scaled H (g := fun _ => 1) measurable_const (by simpa using powInt 0)
  norm_num [ν,Measure.real,Real.volume_Ioc] at r
  exact r

theorem hasExchange (H : Fits l N) : ∃ q, Mean (μ l) exchange q ∧ 0 < q := by
  have r := realization H exch (g := fun x => x) measurable_id (by simpa using powInt 1)
  have e : prod exch (fun x => x) = exchange := by
    funext a
    unfold prod exch exchange K cas
    split <;> push_cast <;> ring
  rw [e] at r
  refine ⟨_,r,?_⟩
  have hd : 0 < (evalI l ones : ℝ) := by exact_mod_cast H.mass
  have he : 0 < (evalI l exch : ℝ) := by exact_mod_cast H.plus
  have hi : 0 < ∫ x, x ∂ν := by
    have := @integral_pow (1/2) 1 1
    rw [intervalIntegral.integral_of_le (by norm_num)] at this
    norm_num at this
    unfold ν
    rw [this]
    norm_num
  positivity

theorem capped (H : Fits l N) : CapData (μ l) (1/16) := by
  refine ⟨by norm_num,fun b j => seen _ ?_, ?_⟩
  · intro c k
    simp only
    by_cases h : c = b ∧ k = j <;> simp [h]
  intro b j f hm hn hi
  have hsub : Ioc (1/2:ℝ) 1 ⊆ Ioc (0:ℝ) 1 := Ioc_subset_Ioc_left (by norm_num)
  have hi' : Integrable (fun x => x^3*f x) ν := hi.mono_set hsub
  have hnorm : ∀ᵐ x ∂ν, ‖f x‖ ≤ 8*(x^3*f x) := by
    filter_upwards [ae_restrict_mem (μ := volume) measurableSet_Ioc] with x hx
    have hp := hn x (hsub hx)
    rw [Real.norm_eq_abs,abs_of_nonneg hp]
    have e := pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 1/2) hx.1.le 3
    linarith only [mul_le_mul_of_nonneg_right e hp]
  have fi := (hi'.const_mul 8).mono' hm.aestronglyMeasurable hnorm
  have fm := scaled H hm fi
  have ma : Measurable (band b j f) := by
    apply meas
    intro c k
    unfold band
    by_cases h : c = b ∧ k = j <;> simp only [h,↓reduceIte] <;> first | exact hm | exact measurable_const
  have he : ∀ᵐ a ∂μ l, ‖band b j f a‖ ≤ f a.x := by
    filter_upwards [supported H.ok] with a ha
    have hp := hn _ ha.2
    unfold band
    split <;> simp [abs_of_nonneg hp,hp]
  have hb := fm.integrable.mono' ma.aestronglyMeasurable he
  refine ⟨hb, ?_⟩
  have hle := integral_mono_ae hb fm.integrable (he.mono fun a h =>
    (le_abs_self _).trans ((Real.norm_eq_abs _).ge.trans h))
  rw [fm.value] at hle
  have ha := integral_mono_ae fi (hi'.const_mul 8)
    (hnorm.mono fun x h => (le_abs_self _).trans ((Real.norm_eq_abs _).ge.trans h))
  rw [integral_const_mul] at ha
  have nn : 0 ≤ᵐ[volume.restrict (Ioc (0:ℝ) 1)] (fun x => x^3*f x) := by
    filter_upwards [ae_restrict_mem (μ := volume) measurableSet_Ioc] with x hx
    exact mul_nonneg (pow_nonneg hx.1.le _) (hn _ hx)
  have hc := integral_mono_measure (Measure.restrict_mono_set volume hsub) nn hi
  have hw : 1 ≤ weight b j := by unfold weight; split <;> linarith [(Nat.cast_nonneg (α := ℝ) j)]
  apply le_trans _ (le_mul_of_one_le_left (integral_nonneg_of_ae nn) hw)
  unfold ν at ha hle
  linarith only [hle,ha,hc]

theorem traced (H : Fits l N) : ∃ n, TraceData (μ l) 1 n := by
  have hi : ∀ b k, Integrable (branch b k) (μ l) := by
    intro b k
    have r := realization H (fun c _ => if c=b then 1 else 0)
      (by fun_prop) (invInt k)
    apply r.integrable.congr
    filter_upwards with a
    simp [prod,branch]
  refine ⟨_,⟨by norm_num,hi _ _,hi _ _,hi _ _,hi _ _,rfl,?_⟩⟩
  have r := realization H bal (by fun_prop) (invInt 1)
  have e : prod bal (fun x => (x⁻¹)^1) = fun a => branch true 1 a - branch false 1 a := by
    funext a
    cases hb : a.B <;> simp [prod,bal,branch,hb]
  have eq := r.value
  rw [e,integral_sub (hi _ _) (hi _ _),H.both] at eq
  exact (sub_eq_zero.mp (by simpa using eq)).symm

theorem packet (H : Fits l N) : ∃ q w, Joint (μ l) q 0 w N := by
  obtain ⟨q,hq,hp⟩ := hasExchange H
  obtain ⟨n,t⟩ := traced H
  have b := realization H (fun c _ => if c then 1 else 0) (by fun_prop) (powInt 0)
  have g := realization H (fun c j => if c && j == 4 then 1 else 0) (by fun_prop) (powInt 0)
  have be : prod (fun c _ => if c then 1 else 0) (fun x => x^0) = inB := by
    funext a
    simp [prod,inB]
  have ge : prod (fun c j => if c && j == 4 then 1 else 0) (fun x => x^0) = inB4 := by
    funext a
    simp [prod,inB4]
  rw [be] at b
  rw [ge] at g
  refine ⟨q,_,supported H.ok,hasOne H,hq,hp,fun _ _ => fitted H,?_,⟨_,b⟩,g,1/16,1,n,capped H,t⟩
  refine ⟨fun _ => 0, ⟨integrable_zero _ _ _,integral_zero _ _⟩,?_⟩
  filter_upwards with a
  unfold inB
  split <;> norm_num

theorem joint_inhabited : ∃ q w, Joint (μ sample) q 0 w 22 := packet sample_fits

end QG.Wit
