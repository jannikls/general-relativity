import Mathlib
open Set Filter Topology Real

namespace Cut

abbrev X := Icc (-1 : ℝ) 1

/-- At a maximum, the derivative of the angular flux is nonpositive.
    Only a derivative of the flux at the extremum is needed. -/
theorem flux_max {y d : ℝ → ℝ} {z b : ℝ}
    (hy : ∀ t ∈ X, HasDerivAt y (d t) t) (hz : z ∈ X)
    (hm : IsMaxOn y X z)
    (hp : HasDerivAt (fun t => (1-t^2)*d t) b z) : b ≤ 0 := by
  by_contra! h
  have zero : (1-z^2)*d z = 0 := by
    rcases hz.1.eq_or_lt with he|hl
    · rw [← he]; norm_num
    rcases hz.2.eq_or_lt with he|hr
    · rw [he]; norm_num
    have H : IsLocalMax y z := hm.isLocalMax (Icc_mem_nhds hl hr)
    rw [H.hasDerivAt_eq_zero (hy z hz), mul_zero]
  have ev := hp.tendsto_slope.eventually (lt_mem_nhds h)
  obtain ⟨U,hu,ho⟩ := mem_nhdsWithin_iff_exists_mem_nhds_inter.mp ev
  obtain ⟨r,hr,hU⟩ := Metric.mem_nhds_iff.mp hu
  have dir : ∀ t ∈ Ioo (-1 : ℝ) 1, |t-z| < r → t ≠ z → 0 < d t / (t-z) := by
    intro t ht hd hn
    have hs : 0 < slope (fun t => (1-t^2)*d t) z t :=
      ho ⟨hU (by rw [Metric.mem_ball, Real.dist_eq]; exact hd), hn⟩
    rw [slope_def_field, zero, sub_zero, mul_div_assoc] at hs
    have pos : 0 < 1-t^2 := by nlinarith [ht.1,ht.2]
    exact pos_of_mul_pos_right hs pos.le
  have co : ContinuousOn y X := fun t ht => (hy t ht).continuousAt.continuousWithinAt
  rcases hz.2.eq_or_lt with he|hlt
  · subst z
    let a := max 0 (1-r/2)
    have ha : a < 1 := max_lt (by norm_num) (by linarith)
    have hl : -1 ≤ a := le_trans (by norm_num : (-1:ℝ) ≤ 0) (le_max_left _ _)
    have ss : Icc a (1 : ℝ) ⊆ X := Icc_subset_Icc hl le_rfl
    obtain ⟨t,ht,ds⟩ := exists_hasDerivAt_eq_slope y d ha (co.mono ss)
      (fun t ht => hy t (ss (Ioo_subset_Icc_self ht)))
    have hh := dir t ⟨hl.trans_lt ht.1, ht.2⟩
      (by rw [abs_lt]; constructor <;> linarith [ht.1, ht.2, show 1-r/2 ≤ a from le_max_right _ _]) ht.2.ne
    have nonneg : 0 ≤ d t := ds.symm ▸ div_nonneg (sub_nonneg.mpr (hm (show a ∈ X from ⟨hl,ha.le⟩))) (by linarith)
    exact (not_lt.mpr (div_nonpos_of_nonneg_of_nonpos nonneg (sub_nonpos.mpr ht.2.le))) hh
  · let a := min 1 (z+r/2)
    have ha : z < a := lt_min hlt (by linarith)
    have hu : a ≤ 1 := min_le_left _ _
    have ss : Icc z a ⊆ X := Icc_subset_Icc hz.1 hu
    obtain ⟨t,ht,ds⟩ := exists_hasDerivAt_eq_slope y d ha (co.mono ss)
      (fun t ht => hy t (ss (Ioo_subset_Icc_self ht)))
    have hh := dir t ⟨hz.1.trans_lt ht.1, ht.2.trans_le hu⟩
      (by rw [abs_lt]; constructor <;> linarith [ht.1, ht.2, show a ≤ z+r/2 from min_le_right _ _]) ht.1.ne'
    have nonpos : d t ≤ 0 := ds.symm ▸ div_nonpos_of_nonpos_of_nonneg
      (sub_nonpos.mpr (hm (show a ∈ X from ⟨hz.1.trans ha.le,hu⟩))) (by linarith)
    exact (not_lt.mpr (div_nonpos_of_nonpos_of_nonneg nonpos (sub_nonneg.mpr ht.1.le))) hh

def Eqn (y d q g : ℝ → ℝ) : Prop :=
  (∀ t ∈ X, HasDerivAt y (d t) t) ∧
  (∀ t ∈ X, HasDerivAt (fun u => (1-u^2)*d u) (q t*y t + g t) t)

theorem comparison {y d q g : ℝ → ℝ} {b : ℝ} (h : Eqn y d q g)
    (hq : ∀ t ∈ X, 0 < q t) (hs : ∀ t ∈ X, 0 ≤ q t*b + g t) :
    ∀ x ∈ X, y x ≤ b := by
  have co : ContinuousOn y X := fun t ht => (h.1 t ht).continuousAt.continuousWithinAt
  obtain ⟨z,hz,hm⟩ := isCompact_Icc.exists_isMaxOn (⟨0,by norm_num⟩ : X.Nonempty) co
  have zf := flux_max h.1 hz hm (h.2 z hz)
  intro x hx
  apply le_trans (hm hx)
  exact le_of_mul_le_mul_left (by linarith [hs z hz]) (hq z hz)

theorem strict_inside {y d q g : ℝ → ℝ} (h : Eqn y d q g)
    (hq : ∀ t ∈ X, 0 < q t) (hg : ∀ t ∈ X, 0 < g t) :
    ∀ x ∈ X, y x < 0 := by
  have co : ContinuousOn y X := fun t ht => (h.1 t ht).continuousAt.continuousWithinAt
  obtain ⟨z,hz,hm⟩ := isCompact_Icc.exists_isMaxOn (⟨0,by norm_num⟩ : X.Nonempty) co
  have hf := flux_max h.1 hz hm (h.2 z hz)
  intro x hx
  apply lt_of_le_of_lt (hm hx)
  by_contra! hh
  linarith [mul_nonneg (hq z hz).le hh, hg z hz]

theorem reverse {y d q g : ℝ → ℝ} (h : Eqn y d q g) :
    Eqn (fun t => -y t) (fun t => -d t) q (fun t => -g t) := by
  refine ⟨fun t ht => (h.1 t ht).neg, ?_⟩
  intro t ht
  convert (h.2 t ht).neg using 1
  · funext u; simp
  · ring

theorem error_bar {y d q g : ℝ → ℝ} {r : ℝ} (h : Eqn y d q g)
    (hq : ∀ t ∈ X, 0 < q t) (hg : ∀ t ∈ X, |g t| ≤ q t*r) :
    ∀ x ∈ X, |y x| ≤ r := by
  intro x hx
  have hi := comparison (b:=r) h hq (fun t ht => by linarith [(abs_le.mp (hg t ht)).1]) x hx
  have lo := comparison (b:=r) (reverse h) hq (fun t ht => by linarith [(abs_le.mp (hg t ht)).2]) x hx
  exact abs_le.mpr ⟨by linarith,hi⟩

theorem positive_flux {y d q g a c t : ℝ → ℝ} (h : Eqn y d q g) (ha : Eqn a c q t)
    (hq : ∀ u ∈ X, 0 < q u) (hg : ∀ u ∈ X, 0 ≤ g u)
    {x : ℝ} (hx : x ∈ X) (hp : a x < y x) : ∃ u ∈ X, 0 < t u := by
  by_contra! hn
  have hy := comparison (b:=0) h hq (fun u hu => by simpa using hg u hu) x hx
  have hh := comparison (b:=0) (reverse ha) hq (fun u hu => by simpa using hn u hu) x hx
  linarith

/-- Divergence of the meridional flux in the round-sphere coordinate. -/
theorem laplace_x {f d : ℝ → ℝ} {x h : ℝ} (hd : HasDerivAt d h x)
    (hf : HasDerivAt f (d x) x) :
    HasDerivAt (fun t => (1-t^2)*d t) ((1-x^2)*h - 2*x*deriv f x) x := by
  rw [hf.deriv]
  convert (((hasDerivAt_id' x).pow 2).const_sub (1:ℝ)).mul hd using 1
  simp; ring

theorem laplace_theta {d : ℝ → ℝ} {u h : ℝ} (hd : HasDerivAt d h (cos u)) :
    HasDerivAt (fun t => -(sin t)^2*d (cos t))
      (sin u*((1-(cos u)^2)*h-2*cos u*d (cos u))) u := by
  convert ((Real.hasDerivAt_sin u).pow 2).neg.mul (hd.comp u (Real.hasDerivAt_cos u)) using 1
  · funext x; simp
  · simp only [Nat.cast_ofNat, Nat.reduceSub, pow_one,Pi.neg_apply,Pi.pow_apply, Function.comp_apply]
    linear_combination -sin u * h * (Real.sin_sq_add_cos_sq u)

/-- Radial determinant derivative times the null growth rate. -/
theorem potential {s a2 w : ℝ} (hs : 0 < s) (ha : a2 = (1-s)*(1+s)) :
    s/(2*(1+s)) * (2*(1+s)-a2*s*w/(2*(1+s))) =
    s-s^2*(1-s)*w/(4*(1+s)) := by
  rw [ha]; field_simp; ring

/-- Increasing displacement plus a secant test at the pole proves first contact there. -/
theorem polar {f : ℝ → ℝ → ℝ} {l r b : ℝ} (hb : b ∈ Icc l r)
    (inc : ∀ t ∈ Icc (0:ℝ) 1, StrictMonoOn (fun a => f a t) (Icc l r))
    (zero : f b 1 = 0)
    (sec : ∀ t ∈ Ico (0:ℝ) 1, 0 < (f b 1-f b t)/(1-t)) :
    (∀ a ∈ Ico l b, ∀ t ∈ Icc (0:ℝ) 1, f a t < 0) ∧
    (∀ t ∈ Ico (0:ℝ) 1, f b t < 0) ∧ (∀ a ∈ Ioc b r, 0 < f a 1) := by
  have h : ∀ t ∈ Ico (0:ℝ) 1, f b t < 0 := by
    intro t ht
    have z := (div_pos_iff_of_pos_right (sub_pos.mpr ht.2)).mp (sec t ht)
    linarith
  refine ⟨?_,h,?_⟩
  · intro a ha t ht
    have v : f a t < f b t := inc t ht ⟨ha.1,ha.2.le.trans hb.2⟩ hb ha.2
    rcases ht.2.eq_or_lt with e|e
    · subst t; rwa [zero] at v
    exact v.trans (h t ⟨ht.1,e⟩)
  · intro a ha
    rw [← zero]
    exact inc 1 (by norm_num) hb ⟨hb.1.trans ha.1.le,ha.2⟩ ha.1

theorem bracket {f : ℝ → ℝ} {l r : ℝ} (hl : l ≤ r)
    (hc : ContinuousOn f (Icc l r)) (hm : StrictMonoOn f (Icc l r))
    (neg : f l < 0) (pos : 0 < f r) : ∃! a, a ∈ Icc l r ∧ f a = 0 := by
  obtain ⟨a,ha,he⟩ := intermediate_value_Icc hl hc (show (0:ℝ) ∈ Icc (f l) (f r) from ⟨neg.le,pos.le⟩)
  exact ⟨a,⟨ha,he⟩,fun b hb => hm.injOn hb.1 ha (hb.2.trans he.symm)⟩

theorem equatorial {f : ℝ → ℝ → ℝ} {l r b : ℝ} (hb : b ∈ Icc l r)
    (inc : ∀ t ∈ Icc (0:ℝ) 1, StrictMonoOn (fun a => f a t) (Icc l r))
    (zero : f b 0 = 0)
    (sec : ∀ t ∈ Ioc (0:ℝ) 1, (f b t - f b 0)/t < 0) :
    (∀ a ∈ Ico l b, ∀ t ∈ Icc (0:ℝ) 1, f a t < 0) ∧
    (∀ t ∈ Ioc (0:ℝ) 1, f b t < 0) ∧ (∀ a ∈ Ioc b r, 0 < f a 0) := by
  have h : ∀ t ∈ Ioc (0:ℝ) 1, f b t < 0 := by
    intro t ht
    have z := ((div_lt_iff₀ ht.1)).mp (sec t ht)
    linarith
  refine ⟨?_,h,?_⟩
  · intro a ha t ht
    have v : f a t < f b t := inc t ht ⟨ha.1,ha.2.le.trans hb.2⟩ hb ha.2
    rcases ht.1.eq_or_lt with e|e
    · subst t; rwa [zero] at v
    exact v.trans (h t ⟨e,ht.2⟩)
  · intro a ha
    nth_rw 1 [← zero]
    exact inc 0 (by norm_num) hb ⟨hb.1.trans ha.1.le,ha.2⟩ ha.1

theorem boson_strict {u v : ℝ} (hu : 0 < u) (hv : 0 < v) (hne : v ≠ u) :
    0 < v * log (v/u) - (1+v) * log ((1+v)/(1+u)) := by
  let w := (1+v)/(1+u)
  have hw : 0 < w := by unfold w; positivity
  have h1 := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos
    (show 0 < w/(v/u) by positivity)) hv.le
  rw [Real.log_div hw.ne' (by positivity)] at h1
  have hn : w ≠ 1 := by
    unfold w
    intro he
    rw [div_eq_iff (by positivity : 1+u ≠ 0)] at he
    exact hne (by linarith)
  have h2 := Real.log_lt_sub_one_of_pos hw hn
  have e : v*(w/(v/u)-1)+(w-1) = 0 := by unfold w; field_simp; ring
  change 0 < v * log (v/u) - (1+v) * log w
  linarith

theorem fermion_strict {u v : ℝ} (hu : 0 < u) (hv : 0 < v)
    (hu' : u < 1) (hv' : v < 1) (hne : v ≠ u) :
    0 < v * log (v/u) + (1-v) * log ((1-v)/(1-u)) := by
  have a : 0 < 1-u := by linarith
  have b : 0 < 1-v := by linarith
  have z : u/v ≠ 1 := by rw [Ne, div_eq_iff hv.ne']; simpa using hne.symm
  have h1 := mul_lt_mul_of_pos_left (Real.log_lt_sub_one_of_pos (by positivity) z) hv
  have h2 := mul_le_mul_of_nonneg_left (Real.log_le_sub_one_of_pos
    (show 0 < (1-u)/(1-v) by positivity)) b.le
  rw [Real.log_div hu.ne' hv.ne'] at h1
  rw [Real.log_div a.ne' b.ne'] at h2
  rw [Real.log_div hv.ne' hu.ne', Real.log_div b.ne' a.ne']
  have he : v*(u/v-1)+(1-v)*((1-u)/(1-v)-1) = 0 := by field_simp; ring
  linarith

theorem first_law {w m o x n n' e temp : ℝ}
    (hx : x = |w-m*o|/temp)
    (branch : w-m*o < 0 → n'-n=e) (other : 0 ≤ w-m*o → n'-n= -e) :
    x*(n'-n) = (o*m-w)*e/temp := by
  rw [hx]
  rcases lt_or_ge (w-m*o) 0 with h|h
  · rw [abs_of_neg h,branch h]; ring
  · rw [abs_of_nonneg h,other h]; ring

theorem clock {p s : ℝ} (hp : 0 < p) :
    (p*(1-s) < 1+s ↔ (p-1)/(p+1) < s) := by
  rw [div_lt_iff₀ (by linarith : 0 < p + 1)]; constructor <;> intro H <;> linarith

theorem strong_floor {s w : ℝ} (hs : 0 < s) (hw : w^2=2) :
    (3-2*w)/4 - s*(1-s)/(4*(1+s)) = (s+1-w)^2/(4*(1+s)) := by
  field_simp
  nlinarith
end Cut
