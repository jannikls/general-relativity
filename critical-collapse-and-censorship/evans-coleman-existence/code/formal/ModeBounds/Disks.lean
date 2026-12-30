module
public import ModeBounds.Winding

/-!
Each accepted segment lies in an open disk missing zero. Its angle increment
is the principal argument of the endpoint quotient.
No derivative of the polygon approximant or of the path is required.
-/
@[expose] public section
namespace ModeBounds

open Function Set Complex MeromorphicOn Filter Topology
open scoped unitInterval

theorem near_slit {x c : ℂ} (h : ‖x - c‖ < ‖c‖) : x / c ∈ slitPlane := by
  have hp := lt_of_le_of_lt (norm_nonneg _) h
  have hn := norm_pos_iff.mp hp
  apply ball_one_subset_slitPlane
  rw [Metric.mem_ball, dist_eq_norm, div_sub_one hn, norm_div]
  exact (div_lt_one hp).mpr h

theorem Winds.close {P F : I → ℂ} {n : ℤ} (h : Winds P n)
    (pc : Continuous P) (fc : Continuous F)
    (pclosed : P 1 = P 0) (fclosed : F 1 = F 0)
    (he : ∀ t, ‖F t - P t‖ < ‖P t‖) : Winds F n := by
  have hs : ∀ t, F t / P t ∈ slitPlane := fun t ↦ near_slit (he t)
  have hc := (fc.div pc h.ne_zero).clog hs
  have hw : Winds (fun t ↦ F t / P t) 0 :=
    ⟨_, hc, fun t ↦ exp_log (slitPlane_ne_zero (hs t)), by simp [pclosed, fclosed]⟩
  have hid : (fun t ↦ F t / P t * P t) = F := by
    funext t
    exact div_mul_cancel₀ _ (h.ne_zero t)
  simpa only [hid, zero_add] using hw.mul h

theorem disk_arg {x c : ℂ} (h : ‖x - c‖ < ‖c‖) :
    |(x / c).arg| < Real.pi / 2 := by
  have hp := lt_of_le_of_lt (norm_nonneg _) h
  have hn := norm_pos_iff.mp hp
  have h1 : ‖x / c - 1‖ < 1 := by
    rw [div_sub_one hn, norm_div]
    exact (div_lt_one hp).mpr h
  have hr := (abs_lt.mp ((abs_re_le_norm _).trans_lt h1)).1
  simp only [sub_re, one_re] at hr
  exact abs_arg_lt_pi_div_two_iff.mpr (Or.inl (by linarith))

theorem disk_quotient {x y c : ℂ} (hx : ‖x - c‖ < ‖c‖) (hy : ‖y - c‖ < ‖c‖) :
    (x / y).arg = (x / c).arg - (y / c).arg := by
  have hc := norm_pos_iff.mp (lt_of_le_of_lt (norm_nonneg _) hx)
  have nx := slitPlane_ne_zero (near_slit hx)
  have ny := slitPlane_ne_zero (near_slit hy)
  have h1 := abs_lt.mp (disk_arg hx)
  have h2 := abs_lt.mp (disk_arg hy)
  have hy' : (y / c)⁻¹.arg = -(y / c).arg := by
    rw [arg_inv, ite_eq_right (slitPlane_arg_ne_pi (near_slit hy))]
  have eq : x / y = (x / c) * (y / c)⁻¹ := by
    rw [← div_eq_mul_inv, div_div_div_cancel_right₀ hc]
  rw [eq, arg_mul nx (inv_ne_zero ny), hy', sub_eq_add_neg]
  rw [hy']
  constructor <;> linarith

theorem local_increment {a b : I} (hab : a ≤ b) {P L : I → ℂ} {c : ℂ}
    (hc : Continuous P) (hl : Continuous L) (hp : ∀ t, exp (L t) = P t)
    (hd : ∀ t ∈ Icc a b, ‖P t - c‖ < ‖c‖) :
    (L b).im - (L a).im = (P b / P a).arg := by
  have ha := left_mem_Icc.mpr hab
  have hb := right_mem_Icc.mpr hab
  rw [disk_quotient (hd b hb) (hd a ha)]
  have hs : ∀ t ∈ Icc a b, P t / c ∈ slitPlane := fun t ht ↦ near_slit (hd t ht)
  let d t := L t - log (P t / c)
  have hdcont : ContinuousOn d (Icc a b) :=
    hl.continuousOn.sub ((hc.div_const c).continuousOn.clog hs)
  have de : ∀ t ∈ Icc a b, exp (d t) = c := by
    intro t ht
    have pt : P t ≠ 0 := hp t ▸ exp_ne_zero (L t)
    unfold d
    rw [exp_sub, hp, exp_log (slitPlane_ne_zero (hs t ht)), div_div_eq_mul_div,
       mul_comm, mul_div_cancel_right₀ _ pt]
  have hde : EqOn d (fun _ ↦ d a) (Icc a b) := by
    refine isCoveringMap_exp.eqOn_of_comp_eqOn isPreconnected_Icc hdcont
      continuousOn_const ?_ ha rfl
    intro t ht
    exact Subtype.ext ((de t ht).trans (de a ha).symm)
  have hdiff : d b = d a := hde hb
  have hi := congrArg Complex.im hdiff
  simp only [d, sub_im, log_im] at hi
  linarith

noncomputable def angle (P : I → ℂ) (v : ℕ → I) (N : ℕ) : ℝ :=
  (∑ i ∈ Finset.range N, (P (v (i+1)) / P (v i)).arg) /
    (2 * Real.pi)

structure Disks (P : I → ℂ) (n : ℤ) where
  N : ℕ
  v : ℕ → I
  c : ℕ → ℂ
  ε : ℝ
  start : v 0 = 0
  finish : v N = 1
  order : ∀ i < N, v i ≤ v (i+1)
  cont : Continuous P
  closedLoop : P 1 = P 0
  err : 0 ≤ ε
  margin : ∀ i < N, ∀ t ∈ Icc (v i) (v (i+1)), ‖P t - c i‖ + ε < ‖c i‖
  lo : n - 1 < angle P v N
  hi : angle P v N < n + 1

theorem Disks.covers {P : I → ℂ} {n : ℤ} (D : Disks P n) (t : I) :
    ∃ i < D.N, t ∈ Icc (D.v i) (D.v (i+1)) := by
  have t0 : (0 : I) < 1 := zero_lt_one
  have he : ∃ k : ℕ, 0 < k ∧ k ≤ D.N ∧ t ≤ D.v k := by
    refine ⟨D.N, ?_, le_rfl, ?_⟩
    · by_contra! h
      have hh := D.finish
      rw [Nat.eq_zero_of_le_zero h, D.start] at hh
      exact t0.ne hh
    · rw [D.finish]
      exact unitInterval.le_one t
  obtain ⟨k, ⟨hpos, hn, ht⟩, hmin⟩ :=
    show ∃ k, (0 < k ∧ k ≤ D.N ∧ t ≤ D.v k) ∧
        ∀ j < k, ¬ (0 < j ∧ j ≤ D.N ∧ t ≤ D.v j) from
        ⟨Nat.find he, Nat.find_spec he, fun _ hj ↦ Nat.find_min he hj⟩
  cases k with
  | zero => omega
  | succ i =>
    refine ⟨i, by omega, ?_, ht⟩
    by_cases h : i = 0
    · rw [h, D.start]
      exact unitInterval.nonneg t
    · by_contra! hu
      exact hmin i (by omega) ⟨by omega, by omega, hu.le⟩

theorem Disks.clearance {P : I → ℂ} {n : ℤ} (D : Disks P n) (t : I) :
    D.ε < ‖P t‖ := by
  obtain ⟨i, hi, ht⟩ := D.covers t
  have h := D.margin i hi t ht
  have hm := norm_sub_le (P t) (P t - D.c i)
  rw [sub_sub_cancel] at hm
  linarith

theorem Disks.winding {P : I → ℂ} {n : ℤ} (D : Disks P n) : Winds P n := by
  have hn : ∀ t, P t ≠ 0 := fun t ↦ norm_pos_iff.mp (D.err.trans_lt (D.clearance t))
  have cv : Convex ℝ I := convex_Icc _ _
  let := cv.contractibleSpace ⟨0, unitInterval.zero_mem⟩
  let := cv.locallyPathConnectedSpace
  obtain ⟨L, ⟨_, he⟩, _⟩ := isCoveringMapOn_exp.existsUnique_continuousMap_lifts
    ⟨P, D.cont⟩ (a₀ := 0) (e₀ := log (P 0)) (exp_log (hn _)) hn
  have hp : ∀ t, exp (L t) = P t := fun t ↦ congrFun he t
  obtain ⟨k, hk⟩ := exp_eq_exp_iff_exists_int.mp
    ((hp 1).trans <| D.closedLoop.trans (hp 0).symm)
  have hd : L 1 - L 0 = k * turn := by rw [hk, add_sub_cancel_left]; rfl
  have ha : angle P D.v D.N = k := by
    unfold angle
    rw [div_eq_iff (by positivity : 2 * Real.pi ≠ 0)]
    calc
      _ = ∑ i ∈ Finset.range D.N, ((L (D.v (i+1))).im - (L (D.v i)).im) := by
        apply Finset.sum_congr rfl
        intro i hi
        have h := Finset.mem_range.mp hi
        exact (local_increment (c := D.c i) (D.order i h) D.cont L.continuous hp fun t ht ↦
          lt_of_le_of_lt (le_add_of_nonneg_right D.err) (D.margin i h t ht)).symm
      _ = _ := by
        rw [Finset.sum_range_sub (fun i ↦ (L (D.v i)).im), D.start, D.finish, ← sub_im, hd]
        simp [turn]
  have lo := D.lo
  have hi := D.hi
  rw [ha] at lo hi
  have klo : n - 1 < k := by exact_mod_cast lo
  have khi : k < n + 1 := by exact_mod_cast hi
  have ek : k = n := by omega
  exact ⟨L, L.continuous, hp, ek ▸ hd⟩

theorem Disks.transfer {P F : I → ℂ} {n : ℤ} (D : Disks P n)
    (hc : Continuous F) (hl : F 1 = F 0) (he : ∀ t, ‖F t - P t‖ ≤ D.ε) :
    Winds F n :=
  D.winding.close D.cont hc D.closedLoop hl fun t ↦ (he t).trans_lt (D.clearance t)

end ModeBounds
