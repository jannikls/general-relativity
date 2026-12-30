module
public import Contours.Crossing
public import Charts.Controls

/-! Independent polygon winding via real projections. The vertices
may differ from the analytic contour values at the partition points.
The endpoint discrepancies telescope in the lifted argument. -/
@[expose] public section
namespace Contours

open Function Set Complex ModeBounds Reduction
open scoped unitInterval

theorem projection_margin {u z p : ℂ} {e : ℝ} (hd : ‖z-p‖ ≤ e)
    (hp : ‖u‖*e < (u*p).re) : 0 < (u*z).re := by
  have he := re_le_norm (u*(p-z))
  rw [norm_mul,norm_sub_rev,mul_sub,sub_re] at he
  linarith only [he,hp,mul_le_mul_of_nonneg_left hd (norm_nonneg u)]

theorem positive_ne {u z : ℂ} (h : 0 < (u*z).re) : u ≠ 0 ∧ z ≠ 0 :=
  mul_ne_zero_iff.mp (by intro he; simp [he] at h)

theorem plane_quotient {u z w : ℂ}
    (hz : 0 < (u*z).re) (hw : 0 < (u*w).re) :
    (w/z).arg = (u*w).arg - (u*z).arg := by
  have h₁ := abs_lt.mp (abs_arg_lt_pi_div_two_iff.mpr (Or.inl hz))
  have h₂ := abs_lt.mp (abs_arg_lt_pi_div_two_iff.mpr (Or.inl hw))
  have he : (u*z)⁻¹.arg = -(u*z).arg := by
    rw [arg_inv,ite_eq_right (slitPlane_arg_ne_pi (Or.inl hz))]
  have hn := slitPlane_ne_zero (show u*z ∈ slitPlane from Or.inl hz)
  have hn' := slitPlane_ne_zero (show u*w ∈ slitPlane from Or.inl hw)
  rw [← mul_div_mul_left w z (positive_ne hz).1,div_eq_mul_inv,
    arg_mul hn' (inv_ne_zero hn),he,sub_eq_add_neg]
  rw [he]
  constructor <;> linarith

theorem halfplane_increment {a b : I} (hab : a ≤ b) {F L : I → ℂ} {u : ℂ}
    (hc : Continuous F) (hl : Continuous L) (hp : ∀ t, exp (L t) = F t)
    (hd : ∀ t ∈ Icc a b, 0 < (u*F t).re) :
    (L b).im - (L a).im = (u*F b).arg - (u*F a).arg := by
  have ha := left_mem_Icc.mpr hab
  have hb := right_mem_Icc.mpr hab
  have hs : ∀ t ∈ Icc a b, u*F t ∈ slitPlane := fun t ht ↦ Or.inl (hd t ht)
  let d t := log (u*F t) - L t
  have hdcont : ContinuousOn d (Icc a b) :=
    ((continuous_const.mul hc).continuousOn.clog hs).sub hl.continuousOn
  have de : ∀ t ∈ Icc a b, exp (d t) = u := by
    intro t ht
    unfold d
    rw [exp_sub, hp, exp_log (slitPlane_ne_zero (hs t ht)),
      mul_div_cancel_right₀ _ (positive_ne (hd t ht)).2]
  have hde : EqOn d (fun _ ↦ d a) (Icc a b) := by
    refine isCoveringMap_exp.eqOn_of_comp_eqOn isPreconnected_Icc hdcont
      continuousOn_const ?_ ha rfl
    intro t ht
    exact Subtype.ext ((de t ht).trans (de a ha).symm)
  have hi := congrArg Complex.im (show d b = d a from hde hb)
  simp only [d,sub_im,log_im] at hi
  linarith

structure PolygonTest (F : I → ℂ) where
  N : ℕ
  v : ℕ → I
  u : ℕ → ℂ
  z : ℕ → ℂ
  r : ℂ
  hN : 0 < N
  start : v 0 = 0
  finish : v N = 1
  order : ∀ i < N, v i ≤ v (i+1)
  cont : Continuous F
  closedLoop : F 1 = F 0
  last : z N = z 0
  rotate : r ≠ 0
  clear : ∀ i ≤ N, (r*z i).im ≠ 0
  transverse : ∀ i < N, (r*z i).im * (r*z (i+1)).im < 0 →
    orient (r*z i) (r*z (i+1)) ≠ 0
  left : ∀ i < N, 0 < (u i*z i).re
  right : ∀ i < N, 0 < (u i*z (i+1)).re
  projection : ∀ i < N, ∀ t ∈ Icc (v i) (v (i+1)), 0 < (u i*F t).re

theorem partition_covers {v : ℕ → I} (h0 : v 0 = 0) {N : ℕ} (hN : 0 < N)
    {t : I} (ht : t ≤ v N) : ∃ i < N, t ∈ Icc (v i) (v (i+1)) := by
  induction N with
  | zero => omega
  | succ n ih =>
    rcases le_or_gt (v n) t with h|h
    · exact ⟨n,by omega,h,ht⟩
    have hn : 0 < n := by
      by_contra! h'
      rw [Nat.eq_zero_of_le_zero h',h0] at h
      exact h.not_ge (unitInterval.nonneg t)
    obtain ⟨i,hi,hu⟩ := ih hn h.le
    exact ⟨i,by omega,hu⟩


variable {F : I → ℂ}

noncomputable def PolygonTest.phase (P : PolygonTest F) (i : ℕ) :=
  (-(P.r*P.z i)).arg + (F (P.v i) / P.z i).arg

noncomputable def PolygonTest.count (P : PolygonTest F) : ℤ :=
  ∑ i ∈ Finset.range P.N, rayStep (P.r*P.z i) (P.r*P.z (i+1))

theorem PolygonTest.step (P : PolygonTest F) {L : I → ℂ} (hl : Continuous L)
    (he : ∀ t, exp (L t) = F t) {i : ℕ} (hi : i < P.N) :
    (L (P.v (i+1))).im - (L (P.v i)).im = P.phase (i+1) - P.phase i +
      rayStep (P.r*P.z i) (P.r*P.z (i+1))*(2*Real.pi) := by
  have h := P.order i hi
  have ha := P.projection i hi _ (left_mem_Icc.mpr h)
  have hb := P.projection i hi _ (right_mem_Icc.mpr h)
  have hc := signed_chord (P.clear i hi.le) (P.clear (i+1) hi) (P.transverse i hi)
  rw [mul_div_mul_left _ _ P.rotate,plane_quotient (P.left i hi) (P.right i hi)] at hc
  unfold phase
  rw [halfplane_increment h P.cont hl he (P.projection i hi),
    plane_quotient (P.left i hi) ha,plane_quotient (P.right i hi) hb]
  linarith only [hc]

theorem PolygonTest.nonzero (P : PolygonTest F) (t : I) : F t ≠ 0 := by
  obtain ⟨i,hi,ht⟩ := partition_covers P.start P.hN (t := t)
    (by rw [P.finish]; exact unitInterval.le_one t)
  exact (positive_ne (P.projection i hi t ht)).2

theorem PolygonTest.winding (P : PolygonTest F) : Winds F P.count := by
  have cv : Convex ℝ I := convex_Icc _ _
  let := cv.contractibleSpace ⟨0, unitInterval.zero_mem⟩
  let := cv.locallyPathConnectedSpace
  obtain ⟨L, ⟨_, he⟩, _⟩ := isCoveringMapOn_exp.existsUnique_continuousMap_lifts
    ⟨F, P.cont⟩ (a₀ := 0) (e₀ := log (F 0)) (exp_log (P.nonzero 0)) P.nonzero
  have hp : ∀ t, exp (L t) = F t := fun t ↦ congrFun he t
  have hv : P.phase P.N = P.phase 0 := by
    unfold phase
    rw [P.last,P.finish,P.start,P.closedLoop]
  have hi : (L 1 - L 0).im = P.count*(2*Real.pi) := by
    have H := Finset.sum_congr (s₁ := Finset.range P.N) rfl
      (fun i hi ↦ P.step L.continuous hp (Finset.mem_range.mp hi))
    rw [Finset.sum_add_distrib,Finset.sum_range_sub P.phase,hv,sub_self,zero_add,
      ← Finset.sum_mul,Finset.sum_range_sub (fun i ↦ (L (P.v i)).im),
      P.finish,P.start,← sub_im] at H
    simpa [count] using H
  obtain ⟨k,hk⟩ := exp_eq_exp_iff_exists_int.mp
    ((hp 1).trans (P.closedLoop.trans (hp 0).symm))
  have hd : L 1 - L 0 = k * turn := by rw [hk,add_sub_cancel_left]; rfl
  rw [hd] at hi
  have hu : (k:ℝ) * (2*Real.pi) = P.count*(2*Real.pi) := by simpa [turn] using hi
  have hh : k = P.count := by
    exact_mod_cast mul_right_cancel₀ (by positivity : 2*Real.pi ≠ 0) hu
  exact ⟨L,L.continuous,hp,hh ▸ hd⟩


theorem projection_disk {u z : ℂ} {d : ℝ} (h : ‖z‖^2 < 2*d*(u*z).re) :
    ‖z - d • star u‖ < ‖d • star u‖ := by
  apply lt_of_pow_lt_pow_left₀ 2 (norm_nonneg _)
  simp [mul_pow,Complex.sq_norm,Complex.normSq_apply] at h ⊢
  linarith only [h]

theorem PolygonTest.centers (P : PolygonTest F) :
    ∃ c : ℕ → ℂ, ∀ i < P.N, ∀ t ∈ Icc (P.v i) (P.v (i+1)), ‖F t - c i‖ < ‖c i‖ := by
  have he : ∀ i, ∃ z : ℂ, i < P.N →
      ∀ t ∈ Icc (P.v i) (P.v (i+1)), ‖F t - z‖ < ‖z‖ := by
    intro i
    by_cases h : i < P.N
    · have hp := P.projection i h
      let g t := ‖F t‖^2/(2*(P.u i*F t).re)
      have hg : ContinuousOn g (Icc (P.v i) (P.v (i+1))) :=
        (P.cont.norm.pow 2).continuousOn.div
          ((continuous_const.mul (Complex.continuous_re.comp
            (continuous_const.mul P.cont))).continuousOn)
          (fun t ht ↦ (mul_pos (by norm_num) (hp t ht)).ne')
      obtain ⟨s,_,hs⟩ := isCompact_Icc.exists_isMaxOn (nonempty_Icc.mpr (P.order i h)) hg
      refine ⟨(g s+1) • star (P.u i),fun _ t ht ↦ projection_disk ?_⟩
      have hh : g t < g s+1 := (hs ht).trans_lt (by linarith)
      have hb := (div_lt_iff₀ (mul_pos (by norm_num : (0:ℝ) < 2) (hp t ht))).mp hh
      linarith only [hb]
    exact ⟨0,fun hi ↦ False.elim (h hi)⟩
  choose c hc using he
  exact ⟨c,hc⟩

theorem PolygonTest.exact_angle (P : PolygonTest F) :
    angle F P.v P.N = P.count := by
  obtain ⟨L,hc,he,hd⟩ := P.winding
  obtain ⟨c,hh⟩ := P.centers
  unfold angle
  rw [div_eq_iff (by positivity : 2 * Real.pi ≠ 0)]
  calc
    _ = ∑ i ∈ Finset.range P.N, ((L (P.v (i+1))).im - (L (P.v i)).im) := by
      apply Finset.sum_congr rfl
      intro i hi
      have h := Finset.mem_range.mp hi
      exact (local_increment (P.order i h) P.cont hc he (hh i h)).symm
    _ = _ := by
      rw [Finset.sum_range_sub (fun i ↦ (L (P.v i)).im), P.start,P.finish, ← sub_im, hd]
      simp [turn]

theorem PolygonTest.disks (P : PolygonTest F) : Nonempty (Disks F P.count) := by
  obtain ⟨c,hc⟩ := P.centers
  exact ⟨{
    N := P.N, v := P.v, c := c, ε := 0, start := P.start, finish := P.finish,
    order := P.order, cont := P.cont, closedLoop := P.closedLoop, err := le_rfl,
    margin := by simpa only [add_zero] using hc,
    lo := by rw [P.exact_angle]; linarith
    hi := by rw [P.exact_angle]; linarith }⟩


theorem polygon_covered {B : ℕ → ℂ → Prop} {l : ℕ} {b : Band}
    (C : Contour) {f : ℂ → ℂ} (ha : AnalyticOnNhd ℂ f C.K)
    (P : PolygonTest (f ∘ C.path)) (hz : P.count = 0)
    (h : ∀ s, HalfPlane s → s.re ≤ 8.9 → (b.lo:ℝ) ≤ 1000*s.im →
      1000*s.im ≤ b.hi → s ∈ C.K ∧ (B l s → f s = 0)) :
    TileCovered B l b := by
  obtain ⟨D⟩ := P.disks
  rw [hz] at D
  apply TileCount.covered
  let W : Count := {
    region := C
    f := f
    analytic := ha
    P := f ∘ C.path
    known := ∅
    forced := by simp
    disks := D
    approx := by
      intro t
      simpa using D.err }
  exact ⟨W,rfl,h⟩

theorem poly_controls (C : Contour) (P : PolygonTest F) (hz : P.count = 0)
    {c r : ℂ} (hc : c ∈ C.K) (hn : c ∉ range C.path) (hr : r ≠ 0) :
    let G := fun t ↦ F t * ((C.path t - c) / r)
    Winds G 1 ∧ Winds (G ∘ unitInterval.symm) (-1) ∧ Winds (F ∘ unitInterval.symm) 0 :=
  Charts.injected C (hz ▸ P.winding) hc hn hr

theorem polygon_agrees {Q : I → ℂ} {n : ℤ} (T : LocalTest F Q n)
    (P : PolygonTest F) : P.count = n :=
  P.winding.unique T.transfer

theorem inflated_leaf {Q : I → ℂ} {n : ℤ} (T : LocalTest F Q n)
    {i : ℕ} (hi : i < T.D.N) {t : I} (ht : t ∈ Icc (T.D.v i) (T.D.v (i+1)))
    (h : ‖Q t‖ ≤ T.ε i) : False := by
  have he := norm_sub_le (Q t) (Q t - T.D.c i)
  rw [sub_sub_cancel] at he
  linarith only [he,T.margin i hi t ht,h]

end Contours
