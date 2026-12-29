import KdsAll.RightBentPhase
import KdsAll.Physical
import KdsAll.Angular

/-! Producing the strict bend (7) from (8), (9), including V(Z)=0. -/
noncomputable section
namespace KdsAll.Right

set_option maxHeartbeats 1300000
open Filter Topology

variable {o Z U Q n m E G r α H f b e a D L : ℝ}

/-- The small increase of the bend is made in an open set. -/
theorem Seven.increase (h : Seven o Z U Q b) : ∃ v, b < v ∧ Seven o Z U Q v := by
  have h1 : ∀ᶠ v in 𝓝 b, v < 1 := gt_mem_nhds h.small
  have h2 : ∀ᶠ v in 𝓝 b, v*(1+4*eta o Z+2*iota o Z) < 3 :=
    (continuousAt_id.mul continuousAt_const).eventually (gt_mem_nhds h.slope)
  have hc : ContinuousAt (fun v : ℝ => (4*v+2*v^2)*(eta o Z+iota o Z)) b := by fun_prop
  have h3 := hc.eventually (gt_mem_nhds h.barrier)
  have h4 : ∀ᶠ v in 𝓝[>] b, b < v ∧ Seven o Z U Q v := by
    filter_upwards [self_mem_nhdsWithin, h1.filter_mono nhdsWithin_le_nhds,
      h2.filter_mono nhdsWithin_le_nhds, h3.filter_mono nhdsWithin_le_nhds]
      with v hv hv1 hv2 hv3
    exact ⟨hv, h.short, hv1, hv2, hv3⟩
  exact h4.exists

/-- Since H + 4 E f is positive, the m ≥ 2 comparison in (8) may be divided
by 4 instead of m². This gives the quadratic envelope without interpolation. -/
theorem quadratic_envelope (hm : m = 1 ∨ 2 ≤ m)
    (hr : 0 < r) (hr' : r ≤ 1/2) (ha : 0 ≤ α) (ha' : 2*α ≤ r)
    (hL : Charts.lower m (m*r) α ≤ L)
    (hH : 0 ≤ H) (hE : 0 < E) (hf : 0 < f)
    (hj : (H+4*E*f)*m^2 + L < 2) : H+4*E*f < 100/27*r^2 := by
  have ht : 0 < H + 4*E*f := by positivity
  rcases hm with rfl | hm
  · rw [one_mul] at hL
    linarith only [hj, hL, (Charts.one_mode hr.le hr' ha ha').1, ht]
  · have hm2 : 4 ≤ m^2 := by nlinarith
    linarith only [mul_le_mul_of_nonneg_left hm2 ht.le, hj, hL,
      Charts.high_mode hm hr.le hr' ha, sq_nonneg (20*r-9)]

theorem three_bounds (hr : 0 < r) (hE : 0 < E) (hH : 0 ≤ H)
    (hf : r < f) (hG : 2*r ≤ G) (hp : 12/5*r^2 < G*f)
    (henv : H+4*E*f < 100/27*r^2) :
    E < G-E ∧ H < (G-E)^2 ∧ 5*H < 8*(G-E)*f := by
  have hEf := mul_lt_mul_of_pos_left hf hE
  have hEr : E < r := by
    apply lt_of_mul_lt_mul_right _ hr.le
    linarith only [hEf,hH,henv,sq_nonneg r]
  refine ⟨by linarith, ?_, ?_⟩
  · have hs : (2*r-E)^2 ≤ (G-E)^2 := by gcongr; linarith
    linarith only [hs,hEf,henv,sq_nonneg r,sq_nonneg E]
  · linarith only [hp,henv,sq_nonneg r,mul_pos hE (hr.trans hf)]

theorem Seven.of_bounds (ho : 1 < o) (hoZ : o < Z)
    (h1 : o < Z-o) (hb : 0 ≤ b) (hb' : b ≤ 1/2)
    (h2 : 5*b*o < gamma U Q*(Z-1)) : Seven o Z U Q b := by
  have ht := sub_pos.mpr hoZ
  have hi : 0 < iota o Z := by unfold iota; positivity
  have he : 0 < eta o Z := div_pos (sub_pos.mpr ho) ht
  have hs : eta o Z + iota o Z < 1 := by
    unfold eta iota
    rw [← add_div, div_lt_iff₀ ht]
    linarith
  refine ⟨by linarith, by linarith, ?_, ?_⟩
  · linarith only [mul_le_mul_of_nonneg_right hb'
      (show 0 ≤ 1 + 4*eta o Z + 2*iota o Z by positivity), hs, hi]
  · have hq : 4*b+2*b^2 ≤ 5*b := by nlinarith
    apply lt_of_le_of_lt (mul_le_mul_of_nonneg_right hq (by positivity))
    unfold eta iota
    field_simp
    linarith only [h2]

/-- Clear the positive denominators in the comparison at b_min. Here s = G - E,
a = A/m and D = Q/m. -/
theorem Seven.normalized {s : ℝ} (ho : 1 < o) (hoZ : o < Z)
    (hn : 0 < n) (ha : 0 < a) (hf : 0 < f) (he : f < e)
    (hT : Z-1 < n) (hD : D = (e-f)+(Z-1)*a) (hod : o*D = Z*(e-f))
    (hG : s*n = (Z-1)*a)
    (hgamma : gamma U Q * D^2 = 4*Z*e*f)
    (hb : 0 ≤ b) (hbD : b*(2*a*D) = H*n)
    (h1 : e/n < s) (h2 : H < s^2) (h3 : 5*H < 8*s*f) : Seven o Z U Q b := by
  have hd := sub_pos.mpr (ho.trans hoZ)
  have hz : 0 < Z := by linarith
  have hD' : 0 < D := by rw [hD]; have := sub_pos.mpr he; positivity
  have hs := (div_lt_iff₀ hn).mp h1
  have hs0 : 0 < s := (div_pos (hf.trans he) hn).trans h1
  have hsa : s < a := by
    apply lt_of_mul_lt_mul_right _ hn.le
    linarith only [hG,mul_lt_mul_of_pos_right hT ha]
  have hsD : s*n < D := by linarith
  apply Seven.of_bounds ho hoZ _ hb
  · apply le_of_mul_le_mul_right _ (show 0 < 2*a*D by positivity)
    have hsn := mul_lt_mul_of_pos_right h2 hn
    have hu := mul_le_mul hsa.le hsD.le (mul_pos hs0 hn).le ha.le
    linarith only [hsn,hbD,hu]
  · have hlast : 5*b*D < 4*(Z-1)*f := by
      apply lt_of_mul_lt_mul_right _ ha.le
      linarith only [mul_lt_mul_of_pos_right h3 hn, hbD, congrArg (fun z => z*f) hG]
    apply lt_of_mul_lt_mul_right _ (sq_nonneg D)
    calc
      _ = 5*b*D*(Z*(e-f)) := by rw [← hod]; ring
      _ < 4*(Z-1)*f*(Z*(e-f)) := mul_lt_mul_of_pos_right hlast (mul_pos hz (sub_pos.mpr he))
      _ < 4*(Z-1)*f*(Z*e) := by gcongr; linarith
      _ = _ := by linear_combination -(Z-1)*hgamma
  · apply lt_of_mul_lt_mul_right _ hD'.le
    linarith only [hod, congrArg (fun z => Z*z) hD, mul_lt_mul_of_pos_left hs hz,
      congrArg (fun z => Z*z) hG, mul_pos hz hf]

end KdsAll.Right

namespace KdsAll.Geometry.Window
open KdsAll.Right
set_option maxHeartbeats 1300000
variable {x c ω m L : ℝ}

/-- The physical normalization makes (H+4Ef)m²+L independent of frequency. -/
theorem endpoint_identity (w : Window x c ω m) (L : ℝ) :
    (-V (U x c ω m) (n x c*L+Z x c+1) (Z x c) / (m^2*n x c)
       + 4*(ξ x c x ω m/m/n x c)*(ξ x c (-d x c) ω m/m))*m^2 + L =
    (2*Z x c-1)/n x c := by
  have := w.prograde
  have := w.toTriangle.n_pos
  have : 0 < Z x c := lt_trans zero_lt_one w.toTriangle.Z_gt
  unfold U V
  field_simp
  ring

theorem bend_exists (w : Window x c ω m) (hm : m = 1 ∨ 2 ≤ m)
    (hL : Charts.lower m (m*(a x c*ω/m)) (α x c) ≤ L)
    (hV : V (U x c ω m) (n x c*L+Z x c+1) (Z x c) ≤ 0) :
    ∃ v, bmin (Z x c) (U x c ω m) (n x c*L+Z x c+1) (A x c ω m) (Q x c ω m) < v ∧
      Seven (o x c ω m) (Z x c) (U x c ω m) (Q x c ω m) v := by
  have t := w.toTriangle
  have hmp := w.prograde
  have hn := t.n_pos
  have hA := w.A_pos
  have hQ := w.Q_pos
  have he := w.ξx_pos
  have hf := w.ξd_pos
  have hH := div_nonneg (neg_nonneg.mpr hV) (show 0 ≤ m^2*n x c by positivity)
  have hr := w.chart.hr
  have hE : 0 < ξ x c x ω m/m/n x c := by positivity
  have hf' : 0 < ξ x c (-d x c) ω m/m := by positivity
  obtain ⟨hl,hl',hr',hr''⟩ := w.frequency_bounds
  have henv := quadratic_envelope hm hr (hr'.trans hr'').le t.α_nn (hl.trans hl'.le)
    hL hH hE hf' ((w.endpoint_identity L).trans_lt t.endpoint_bound)
  have h1 := w.chart.right_f
  have h2 := w.chart.G_two
  have h3 := w.chart.right_Gf
  rw [w.f_eq] at h1 h3
  rw [w.G_eq] at h2 h3
  obtain ⟨hs,hH',hfb⟩ := three_bounds hr hE hH h1 h2 h3 henv
  apply Seven.increase
  have he' : ξ x c (-d x c) ω m / m < ξ x c x ω m / m :=
    div_lt_div_of_pos_right (by linarith only [w.residue_difference,hA,w.B_neg]) hmp
  refine Seven.normalized (a := A x c ω m/m) (D := Q x c ω m/m)
    w.o_bounds.1 w.o_bounds.2 hn (by positivity) hf' he' ?_ ?_ ?_ ?_ ?_
    (div_nonneg (neg_nonneg.mpr hV) (by positivity)) ?_ hs hH' hfb
  · have hT := (div_lt_iff₀ hn).mp t.T_lt
    unfold Z
    linarith
  · rw [← sub_div, w.residue_difference]
    unfold Q
    ring
  · rw [← sub_div, w.residue_difference]
    unfold o
    field_simp
  · unfold Z
    field_simp
    ring
  · unfold gamma U
    field_simp
  · unfold bmin
    field_simp


theorem phase_exists (w : Window x c ω m) (hm : m = 1 ∨ 2 ≤ m)
    (hL : Charts.lower m (m*(a x c*ω/m)) (α x c) ≤ L) :
    ∃ k, Allowed (o x c ω m) (Z x c) (U x c ω m) (Q x c ω m) k ∧
      0 < VStar (o x c ω m) (Z x c) (U x c ω m) (n x c*L+Z x c+1) (Q x c ω m) k (Z x c) := by
  rcases le_or_gt (V (U x c ω m) (n x c*L+Z x c+1) (Z x c)) 0 with hv | hv
  · obtain ⟨v,hb,h7⟩ := w.bend_exists hm hL hv
    have hv0 : 0 ≤ v := le_trans
      (div_nonneg (neg_nonneg.mpr hv) (mul_nonneg (mul_nonneg (by norm_num) w.A_pos.le)
        w.Q_pos.le)) hb.le
    have hA : Q x c ω m*(Z x c-o x c ω m) = Z x c*(Z x c-1)*A x c ω m := by
      rw [← w.q_linear]
      ring
    exact ⟨_,bend_allowed w.o_bounds.2 hv0 h7,
      horizon_positive w.o_bounds.1 w.o_bounds.2 w.Q_pos hA hb⟩
  · exact ⟨0,Or.inl ⟨rfl,w.U_pos.le⟩,by simpa [VStar] using hv⟩

end KdsAll.Geometry.Window
