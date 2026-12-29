import ReturnPath

noncomputable section
namespace Inverse
set_option autoImplicit false
set_option maxHeartbeats 1400000
open Exterior Front Joined Set Filter Topology ReturnPath
open scoped ContDiff

theorem scalar_implicit {E : Type} [NormedAddCommGroup E] [NormedSpace ℝ E] [CompleteSpace E]
    (G : E × ℝ → ℝ) (x : E) (r k : ℝ)
    (smooth : ContDiffAt ℝ ∞ G (x,r))
    (dG : HasDerivAt (fun t => G (x,t)) k r) (nk : k ≠ 0) :
    ∃ R : E → ℝ, R x = r ∧ ContDiffAt ℝ ∞ R x ∧
      (∀ᶠ t in 𝓝 x, G (t,R t) = G (x,r)) ∧
      ∀ᶠ w in 𝓝 (x,r), G w = G (x,r) ↔ R w.1 = w.2 := by
  have n : (∞ : ℕ∞ω) ≠ 0 := by simp
  let L := fderiv ℝ G (x,r) ∘L ContinuousLinearMap.inr ℝ E ℝ
  have d0 := (smooth.differentiableAt n).hasFDerivAt
  have eq : L 1 = k := (d0.comp_hasDerivAt r
    ((hasDerivAt_const r x).prodMk (hasDerivAt_id' r))).unique dG
  have eq' (t : ℝ) : L t = t*k := by
    simpa [eq] using (map_smul L t (1:ℝ))
  have inv : L.IsInvertible := by
    refine ContinuousLinearMap.IsInvertible.of_inverse
      (g := k⁻¹ • ContinuousLinearMap.id ℝ ℝ) ?_ ?_ <;> ext
    · change L (k⁻¹ * 1) = 1
      rw [eq']
      field_simp
    · change k⁻¹ * L 1 = 1
      rw [eq,inv_mul_cancel₀ nk]
  exact ⟨smooth.implicitFunction n inv, smooth.implicitFunction_apply_self n inv,
    smooth.contDiffAt_implicitFunction n inv,smooth.eventually_apply_implicitFunction n inv,
    smooth.eventually_apply_eq_iff_implicitFunction n inv⟩

theorem at_turn (l : Leaf) :
    H l.p l.R = 0 ∧ HasDerivAt (H l.p) (2*M (l.p/1000)*(-3+2*a l)/l.R) l.R ∧
    2*M (l.p/1000)*(-3+2*a l)/l.R < 0 := by
  obtain ⟨_,m,_,_,ha⟩ := numbers l
  have R : 0 < l.R := by linarith [l.radius]
  have z : 0 < M (l.p/1000) := by linarith
  have e := profile l 1
  rw [mul_one] at e
  have z0 : H l.p l.R = 0 := by rw [e]; ring
  refine ⟨z0,?_,div_neg_of_neg_of_pos (mul_neg_of_pos_of_neg (by positivity)
    (by linarith [ha.2])) R⟩
  have D := hasDerivAt_id' l.R
  convert (((D.pow 3).const_mul l.p |>.div_const 6 |>.const_sub (2*M (l.p/1000))).add
    ((D.pow 5).const_mul (d l.p ^ 2))) using 1
  · rfl
  · unfold H at z0
    unfold a
    field_simp
    linear_combination -18*z0

theorem local_radius (l : Leaf) :
    ∃ R : ℝ → ℝ, R l.p = l.R ∧ ContDiffAt ℝ ∞ R l.p ∧
      (∀ᶠ p in 𝓝 l.p, H p (R p) = 0) ∧
      ∀ᶠ w : ℝ × ℝ in 𝓝 (l.p,l.R), H w.1 w.2 = 0 ↔ R w.1 = w.2 := by
  obtain ⟨h0,h1,h2⟩ := at_turn l
  have q := l.pos
  have h : ContDiffAt ℝ ∞ (fun w : ℝ × ℝ => H w.1 w.2) (l.p,l.R) := by
    unfold H M d L
    fun_prop (disch := dsimp; positivity)
  obtain ⟨R,x,y,t,u⟩ := scalar_implicit _ _ _ _ h h1 h2.ne
  exact ⟨R,x,y,by simpa only [h0] using t,by simpa only [h0] using u⟩

theorem unique_radius (l m : Leaf) (p : l.p = m.p) : l.R = m.R := by
  have cmp (i j : Leaf) (h : i.p = j.p) : i.R ≤ j.R := by
    by_contra! e
    have H0 := regular i j.R j.radius e _ ⟨Real.sqrt_nonneg _,le_rfl⟩
    rw [Real.sq_sqrt (by linarith [j.radius] : 0 ≤ j.R),h,(at_turn j).1] at H0
    exact lt_irrefl _ H0
  exact le_antisymm (cmp l m p) (cmp m l p.symm)

def radius (p : ℝ) : ℝ := by
  classical
  exact if h : ∃ l : Leaf, l.p = p then (Classical.choose h).R else 0

theorem inverse (l : Leaf) : radius l.p = l.R := by
  have h : ∃ m : Leaf, m.p = l.p := ⟨l,rfl⟩
  unfold radius
  rw [dite_eq_left h]
  exact unique_radius _ _ (Classical.choose_spec h)

theorem smooth_inverse (l : Leaf) (hr : 2 < l.R) : ContDiffAt ℝ ∞ radius l.p := by
  obtain ⟨R,x,y,t,_⟩ := local_radius l
  obtain ⟨q,hq,_,_,u,_⟩ := global_fold l.R hr.le
  have cap' : l.p/1000 < cutoff l.R := (u _ l.capq l.root).symm ▸ hq.2
  have hR : 2 < R l.p := x.symm ▸ hr
  have h : ContinuousAt (fun p => cutoff (R p)) l.p := by
    have c := y.continuousAt
    unfold cutoff scale
    fun_prop (disch := nlinarith [show (2:ℝ)^3 ≤ (R l.p)^3 by gcongr])
  have e : ∀ᶠ p in 𝓝 l.p, p/1000 < cutoff (R p) :=
    (continuousAt_id.div_const (1000:ℝ)).eventually_lt h (by simp [x,cap'])
  apply y.congr_of_eventuallyEq
  filter_upwards [t,e,y.continuousAt.eventually (lt_mem_nhds hR),
    lt_mem_nhds l.pos] with p hp hc h2 h0
  have f : F (R p) (p/1000) = 0 := by
    have g := F_formula p (R p)
    rw [hp,mul_zero] at g
    exact g.symm
  exact inverse ⟨p,R p,h0,h2.le,⟨by positivity,hc.le⟩,f⟩



theorem range_full (l : Leaf) (h : l.R = 2) (p : ℝ) (hp : p ∈ Ioc 0 l.p) :
    ∃ m : Leaf, m.p = p ∧ m.R = radius p := by
  obtain ⟨pq,pos,_,_,uniq,ok⟩ := global_fold 2 (by norm_num)
  have f0 := l.root
  have cap0 := l.capq
  rw [h] at cap0 f0
  have e := uniq _ cap0 f0
  have z : 0 < p/1000 := by linarith [hp.1]
  have low : 0 ≤ F 2 (p/1000) := by
    rcases hp.2.eq_or_lt with q|q
    · rw [q,f0]
    · exact (ok _ ⟨z.le,by linarith⟩).le
  have hb : ∀ t : ℝ, 2 ≤ t → 0 < scale t + 4 := fun t ht => by
    linarith [(interval_bounds t ht).1]
  have co : ContinuousOn cutoff (Ici 2) := by
    unfold cutoff
    exact continuousOn_const.div (g := fun r => scale r + 4) (by unfold scale; fun_prop) (fun t ht => (hb t ht).ne')
  let u := 4+2/p
  have p0 := hp.1
  have u4 : 4 ≤ u := le_add_of_nonneg_right (by positivity)
  have u2 : 2 ≤ u := by linarith
  have cu : cutoff u ≤ p/1000 := by
    rw [cutoff,div_le_div_iff₀ (hb u u2) (by norm_num)]
    have uu : p*u = p*4+2 := by unfold u; field_simp
    unfold scale
    have hu : 12*u ≤ u^3 := by
      nlinarith [mul_nonneg (show 0 ≤ u-4 by nlinarith) (sq_nonneg u)]
    nlinarith [mul_le_mul_of_nonneg_left hu p0.le]
  obtain ⟨v,hv,cv⟩ := intermediate_value_Icc' u2
    (co.mono Icc_subset_Ici_self) (show p/1000 ∈ Icc _ _ from ⟨cu,by linarith [hp.2,pos.2]⟩)
  have fv := endpoint v hv.1
  rw [cv] at fv
  have cf : Continuous (fun r => F r (p/1000)) := by unfold F scale; fun_prop
  obtain ⟨w,hw,fw⟩ := intermediate_value_Icc' hv.1 cf.continuousOn
    (show (0:ℝ) ∈ Icc _ _ from ⟨fv.le,low⟩)
  have wc : p/1000 ≤ cutoff w := by
    rw [← cv,cutoff,cutoff,div_le_div_iff₀ (hb v hv.1) (hb w hw.1)]
    unfold scale
    linarith [show w^3 ≤ v^3 by have := hw.2; have := hw.1; gcongr]
  let m : Leaf := ⟨p,w,p0,hw.1,⟨z.le,wc⟩,fw⟩
  exact ⟨m,rfl,(inverse m).symm⟩

end Inverse
