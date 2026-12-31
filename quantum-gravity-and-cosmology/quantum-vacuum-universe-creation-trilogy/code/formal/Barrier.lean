module
public import Sharp

@[expose] public section
open Real Set intervalIntegral MeasureTheory
noncomputable section
namespace Polar

/- A supersolution for the signed prefix theorem. Its terminal velocity
   is strictly negative. No critical-slope input or quadrature required. -/
def j : ℝ := 31582336064 / 10^14
def q : ℝ := 68417663936 / 10^14
def pad (t : ℝ) : ℝ := 1 - j*t + 1/10^12
def force (E : ℝ → ℝ) (t : ℝ) : ℝ := pad t * E t
def U (E : ℝ → ℝ) (t : ℝ) : ℝ := -j + primitive (force E) t
def Y (E : ℝ → ℝ) (t : ℝ) : ℝ := 1 + primitive (U E) t

theorem pad_range (t : ℝ) (ht : t ∈ Icc 0 1) : 0 ≤ pad t ∧ pad t ≤ 2 := by
  unfold pad j
  constructor <;> linarith only [ht.1,ht.2]

theorem reference_bounds (β : ℝ) (hb : Calibration β) :
    0 < 100*β ∧ 100*β ≤ 1/10^76 ∧ 0 < L^2 ∧ L^2*c^2 ≤ 100*β ∧
    primitive (env (100*β) (L^2)) 1 < 315923136535/10^15 := by
  obtain ⟨hl,lp,hh,_,hu⟩ := scale β hb
  have b : 0 < β := by linarith only [hl]
  refine ⟨by positivity,by linarith only [hb.2],by positivity,
    by unfold c; linarith only [hl,hh],?_⟩
  apply lt_trans (env_bound _ _ (by positivity) (by positivity))
  have h : √(100*β*L^2) < 315923136535/(2*10^15) := by
    apply (Real.sqrt_lt (by positivity) (by norm_num)).mpr
    linarith only [hu]
  linarith only [h]

theorem force_cont (E : ℝ → ℝ) (he : Continuous E) : Continuous (force E) := by
  exact Continuous.mul (by unfold pad; fun_prop) he

theorem U_cont (E : ℝ → ℝ) (he : Continuous E) : Continuous (U E) := by
  exact continuous_const.add (prim_cont _ (force_cont E he))

theorem Y_cont (E : ℝ → ℝ) (he : Continuous E) : Continuous (Y E) := by
  exact continuous_const.add (prim_cont _ (U_cont E he))

theorem U_deriv (E : ℝ → ℝ) (he : Continuous E) (t : ℝ) :
    HasDerivAt (U E) (pad t * E t) t := by
  exact (prim_deriv _ (force_cont E he) t).const_add (-j)

theorem Y_deriv (E : ℝ → ℝ) (he : Continuous E) (t : ℝ) :
    HasDerivAt (Y E) (U E t) t := by
  exact (prim_deriv _ (U_cont E he) t).const_add 1

theorem Y_pos (E : ℝ → ℝ) (he : Continuous E) (hp : ∀ t, 0 < E t)
    (t : ℝ) (ht : t ∈ Icc 0 1) : 0 < Y E t := by
  have h : (∫ _ in (0:ℝ)..t, -j) ≤ primitive (U E) t := by
    refine integral_mono_on ht.1 intervalIntegrable_const ((U_cont E he).intervalIntegrable _ _)
      (fun s hs => le_add_of_nonneg_right ?_)
    exact intervalIntegral.integral_nonneg hs.1 (fun u hu => mul_nonneg
      (pad_range u ⟨hu.1,hu.2.trans (hs.2.trans ht.2)⟩).1 (hp u).le)
  rw [intervalIntegral.integral_const, smul_eq_mul] at h
  unfold j at h
  unfold Y
  linarith only [h,ht.2]

theorem Y_upper (B K t : ℝ) (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B)
    (hb' : B ≤ 1/10^76) (ht : t ∈ Icc 0 1) : Y (env B K) t ≤ pad t := by
  let E := env B K
  have he := env_cont B K hb hk
  have h := drop (fun s => Y E s + (t-s)*U E s - 2*G B s)
    (fun s => (t-s)*(pad s*E s) - 2*g B s) t ht.1
    ((((Y_cont _ he).continuousOn).add ((continuousOn_const.sub (continuousOn_id' _)).mul
      (U_cont _ he).continuousOn)).sub (continuousOn_const.mul (G_cont B t ht.2)))
    (by
      intro s hu
      convert ((Y_deriv E he s).add (((hasDerivAt_id' s).const_sub t).fun_mul
        (U_deriv E he s))).sub ((G_deriv B s (hu.2.le.trans ht.2)).const_mul 2) using 1
      ring)
    (by
      intro s hu
      have hh := pad_range s ⟨hu.1.le,hu.2.le.trans ht.2⟩
      have h' : (t-s)*pad s ≤ (1-s)*2 := mul_le_mul (sub_le_sub_right ht.2 _)
        hh.2 hh.1 (sub_nonneg.mpr (hu.2.le.trans ht.2))
      have m := mul_le_mul_of_nonneg_right h' (env_pos B K s hb hk).le
      unfold E
      linarith only [m,weighted B K s hb hk hs (hu.2.le.trans ht.2)])
  have h0 : U E 0 = -j := by simp [U,prim_zero]
  have y0 : Y E 0 = 1 := by simp [Y,prim_zero]
  rw [h0,y0] at h
  unfold E at h
  unfold pad
  linarith only [h,G_bound B t hb ht.2,hb']

theorem U_negative (B K t : ℝ) (hb : 0 < B) (hk : 0 < K) (hs : K*c^2 ≤ B)
    (hb' : B ≤ 1/10^76) (hm : primitive (env B K) 1 < 315923136535/10^15)
    (ht : t ∈ Icc 0 1) : U (env B K) t < 0 := by
  let E := env B K
  have he := env_cont B K hb hk
  let a := 1 - j + 1/10^12
  have h := drop (fun s => U E s - a*primitive E s - j*G B s)
    (fun s => pad s*E s - a*E s - j*g B s) t ht.1
    (((U_cont _ he).continuousOn.sub (continuousOn_const.mul
      (prim_cont _ he).continuousOn)).sub (continuousOn_const.mul (G_cont B t ht.2)))
    (by
      intro s hu
      exact ((U_deriv E he s).sub ((prim_deriv E he s).const_mul a)).sub
        ((G_deriv B s (hu.2.le.trans ht.2)).const_mul j))
    (by
      intro s hu
      have m := weighted B K s hb hk hs (hu.2.le.trans ht.2)
      unfold pad a E j
      linarith only [m])
  have h0 : U E 0 = -j := by simp [U,prim_zero]
  rw [h0,prim_zero] at h
  have mass := ((prim_mono _ he (fun s => env_pos B K s hb hk)).monotone ht.2).trans_lt hm
  unfold E a j at h
  linarith only [h,mass,G_bound B t hb ht.2,hb']

end Polar
