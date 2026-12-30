import Horizon

set_option autoImplicit false
set_option maxHeartbeats 900000
noncomputable section
open Horizon Set Filter Topology
namespace Attack

theorem reject_completed_square (x y u v : ℝ) :
    1 ≤ x^2+y^2+u^2+v^2+2*(x*u+y*v) := by
  nlinarith [sq_nonneg (x+u), sq_nonneg (y+v)]

theorem reject_contraction {M A E : ℝ} (he : E < 1)
    (h : M ≤ A + E*M) : M ≤ A/(1+E) := by
  apply (le_div_iff₀ (by linarith : 0 < 1-E)).2
  linarith

theorem reject_telescoping {K l : ℝ} (hK : 0 ≤ K) (hl : 1 < l) :
    K/l^3 ≤ K/2/(l-1)^2 - K/l^2 := by
  have hp : 0 < l-1 := by linarith
  have hl' : 0 < l := by linarith
  field_simp
  nlinarith [mul_nonneg hK hp.le]

theorem reject_tail {a : ℕ → ℝ} {K : ℝ} {N : ℕ} (hn : 0 < N)
    (hK : 0 ≤ K) (ha : ∀ i, 0 ≤ a i)
    (hb : ∀ i : ℕ, N < i → a i ≤ K/(i:ℝ)^3) :
    Summable (fun i : ℕ => a (i+(N+1))) ∧
    (∑' i : ℕ, a (i+(N+1))) ≤ K/3/(N:ℝ)^2 := by
  let b := fun i : ℕ => a (i+(N+1))
  have hi (m : ℕ) : ∑ i ∈ Finset.range m, b i ≤ K/2/(N:ℝ)^2 - K/2/((m:ℝ)+N)^2 := by
    induction m with
    | zero => simp
    | succ m ih =>
      rw [Finset.sum_range_succ, Nat.cast_succ]
      have h := (hb (m+(N+1)) (by omega)).trans (telescoping hK (by exact_mod_cast
        (show 1 < m+(N+1) by omega)))
      push_cast at h
      rw [show (m:ℝ)+(N+1)-1 = m+N by ring, show (m:ℝ)+(N+1) = m+1+N by ring] at h
      exact (add_le_add ih h).trans (by linarith)
  have bound (m : ℕ) : ∑ i ∈ Finset.range m, b i ≤ K/2/(N:ℝ)^2 :=
    (hi m).trans (sub_le_self _ (by positivity))
  have hs := summable_of_sum_range_le (f := b) (fun _ => ha _) bound
  exact ⟨hs, le_of_tendsto hs.hasSum.tendsto_sum_nat (Eventually.of_forall bound)⟩

theorem reject_all_modes {a : ℕ → ℝ} {K L : ℝ} {N : ℕ} (hn : 0 < N)
    (hK : 0 ≤ K) (ha : ∀ i, 0 ≤ a i) (hL : 0 < L) (hl : L ≤ a 0)
    (hb : ∀ i : ℕ, N < i → a i ≤ K/(i:ℝ)^3) :
    Summable a ∧ 0 < ∑' i, a i ∧ 2*L ≤ ∑' i, a i ∧
    (∑' i, a i) ≤ (∑ i ∈ Finset.range (N+1), a i) + K/2/(N:ℝ)^2 := by
  obtain ⟨h,hh⟩ := tail hn hK ha hb
  have hs : Summable a := (summable_nat_add_iff (N+1)).mp h
  have low := hl.trans (hs.le_tsum 0 fun i _ => ha i)
  refine ⟨hs, hL.trans_le low, low, ?_⟩
  rw [← hs.sum_add_tsum_nat_add (N+1)]
  exact add_le_add le_rfl hh

theorem reject_ward_limit {I L A a : ℝ} (ha : 0 < a) (hA : 0 < A)
    (ward : I-2*L = 2*a^2*A) : 2*L > I := by
  have h : 0 < 2*a^2*A := by positivity
  linarith

theorem reject_affine_limit {T F : ℝ → ℝ} {C c : ℝ} {p : ℕ} (hc : c ≠ 0)
    (hT : Tendsto T (𝓝[>] 0) (𝓝 C))
    (hF : Tendsto (fun x => F x / x^p) (𝓝[>] 0) (𝓝 c)) :
    Tendsto (fun x => x^(2*p)*(4*T x/F x^2)) (𝓝[>] 0) (𝓝 (2*C/c^2)) := by
  have hl := (hT.const_mul 4).div (hF.pow 2) (pow_ne_zero 2 hc)
  apply hl.congr'
  filter_upwards with x
  simp only [Pi.div_apply]
  rw [div_pow, div_div_eq_mul_div, mul_comm 2 p, pow_mul]
  ring

theorem reject_cubic_sign {C c : ℝ} (hc : c ≠ 0) (hC : 0 < C) :
    0 < -4*C/c^2 := by
  positivity

theorem reject_simple_RN {κ C : ℝ} :
    4*C/(-2*κ)^2 = -C/κ^2 := by
  by_cases h : κ = 0
  · simp [h]
  field_simp
  ring

theorem reject_integrate_power {F d : ℝ → ℝ} {n : ℕ} {L : ℝ}
    (hd : ∀ x, 0 < x → HasDerivAt F (d x) x)
    (hl : Tendsto (fun x => d x / x^n) atTop (𝓝 L)) :
    Tendsto (fun x => F x / x^(n+1)) atTop (𝓝 (L/(n+2 : ℝ))) := by
  rw [Metric.tendsto_nhds]
  intro ε he
  have hn : (0:ℝ) < n+1 := by positivity
  obtain ⟨A,hA⟩ := eventually_atTop.1
    ((Metric.tendsto_nhds.1 hl (ε/2*(n+1)) (by positivity)).and (eventually_gt_atTop 0))
  have ha := (hA A le_rfl).2
  let C := F A - L/(n+1)*A^(n+1)
  have hc : Tendsto (fun x : ℝ => C / x^(n+1)) atTop (𝓝 0) :=
    tendsto_const_nhds.div_atTop (tendsto_pow_atTop (by omega))
  filter_upwards [eventually_gt_atTop A, Metric.tendsto_nhds.1 hc (ε/2) (by positivity)] with x hx hC
  have hx0 := ha.trans hx
  obtain ⟨t,ht,eq⟩ := exists_ratio_hasDerivAt_eq_ratio_slope F d hx
    (fun y hy => (hd y (ha.trans_le hy.1)).continuousAt.continuousWithinAt)
    (fun y hy => hd y (ha.trans hy.1)) (fun y => y^(n+1))
    (fun y => (n+1:ℝ)*y^n) (by fun_prop)
    (fun y _ => by simpa using hasDerivAt_pow (n+1) y)
  have ht0 := ha.trans ht.1
  have hpow : A^(n+1) ≤ x^(n+1) := by gcongr
  have hbd := (hA t ht.1.le).1
  rw [Real.dist_eq] at hbd ⊢
  rw [Real.dist_eq, sub_zero] at hC
  have iden : F x / x^(n+1) - L/(n+1) =
      (d t / t^n - L) / (n+1) * ((x^(n+1)-A^(n+1))/x^(n+1)) + C/x^(n+1) := by
    dsimp [C]
    field_simp
    linarith
  rw [iden]
  apply lt_of_le_of_lt (abs_add_le _ _)
  rw [abs_mul, abs_div, abs_of_pos hn, abs_of_nonneg
    (show 0 ≤ (x^(n+1)-A^(n+1))/x^(n+1) from div_nonneg (by linarith) (by positivity))]
  have frac : (x^(n+1)-A^(n+1))/x^(n+1) ≤ 1 := by
    rw [div_le_iff₀ (by positivity)]
    linarith [show 0 < A^(n+1) by positivity]
  have h := mul_le_of_le_one_right (div_nonneg (abs_nonneg _) hn.le) frac
    (a := |d t / t^n - L| / (n+1))
  linarith [(div_lt_iff₀ hn).2 hbd]

theorem reject_advanced {x f : ℝ → ℝ} {n : ℕ} {c : ℝ}
    (dx : ∀ v, 0 < v → HasDerivAt x (f v/2) v)
    (hx : ∀ v, 0 < v → 0 < x v)
    (h : Tendsto (fun v => f v / x v^(n+2)) atTop (𝓝 c)) :
    Tendsto (fun v => (x v ^ (n+1))⁻¹ / v) atTop (𝓝 (-((n:ℝ)+1)*c/3)) := by
  let d := fun v => -((n:ℝ)+1)*(f v / x v^(n+2))/2
  have hd : Tendsto d atTop (𝓝 (-((n:ℝ)+1)*c/2)) :=
    (h.const_mul _).div_const _
  have deriv (v : ℝ) (hv : 0 < v) :
      HasDerivAt (fun t => (x t ^ (n+1))⁻¹) (d v) v := by
    have hh := ((dx v hv).pow (n+1)).inv (pow_ne_zero _ (hx v hv).ne')
    convert hh using 1
    dsimp [d]
    push_cast
    have hp := (hx v hv).ne'
    rw [pow_succ (x v) (n+1), pow_succ (x v) n]
    field_simp
  have hd' : Tendsto (fun v => d v/v^0) atTop (𝓝 (-((n:ℝ)+1)*c/2)) := by simpa using hd
  simpa using (integrate_power deriv hd')

theorem reject_rayleigh {x r t a g H σ : ℝ} (ht : a ≤ 4*Real.pi*g*t+(σ-H)/2)
    (hr : 0 < r) (eq : x = -(4*Real.pi*g*t+(σ-H)/2)*r) :
    x ≥ -a*r := by
  exact eq.le.trans (mul_le_mul_of_nonneg_right (neg_le_neg ht) hr.le)

theorem reject_no_pencil {r u w : ℝ → ℝ} {a b k : ℝ} (hab : a < b) (hk : 0 < k)
    (length : Real.pi ≤ k*(b-a))
    (hr : ∀ t ∈ Icc a b, HasDerivAt r (u t) t)
    (hu : ∀ t ∈ Icc a b, HasDerivAt u (w t) t)
    (focus : ∀ t ∈ Icc a b, w t ≤ -k^2*r t) :
    ∃ t ∈ Icc a b, r t ≤ -1 := by
  by_contra! h
  let y := fun t => Real.arctan (u t/(k*r t))
  let D := fun t => 1/(1+(u t/(k*r t))^2) *
    ((w t*(k*r t)-u t*(k*u t))/(k*r t)^2)
  have dy (t) (ht : t ∈ Icc a b) : HasDerivAt y (D t) t :=
    ((hu t ht).div ((hr t ht).const_mul k) (mul_pos hk (h t ht)).ne').arctan
  obtain ⟨t,ht,he⟩ := exists_hasDerivAt_eq_slope y D hab
    (fun z hz => (dy z hz).continuousAt.continuousWithinAt)
    (fun z hz => dy z (Ioo_subset_Icc_self hz))
  have hm := Ioo_subset_Icc_self ht
  have hp := h t hm
  have dd : D t ≤ -k := by
    dsimp [D]
    field_simp
    nlinarith [mul_le_mul_of_nonneg_right (focus t hm) hp.le,
      mul_le_mul_of_nonneg_right (focus t hm) (mul_pos hk hp).le]
  rw [he, div_le_iff₀ (sub_pos.mpr hab)] at dd
  dsimp [y] at dd
  linarith [Real.arctan_lt_pi_div_two (u a/(k*r a)), Real.neg_pi_div_two_lt_arctan (u b/(k*r b))]

theorem reject_sixth_power {r u w : ℝ → ℝ} {a A : ℝ} (ha : 0 < a) (margin : 1024*a^4 ≤ A)
    (hr : ∀ t ∈ Icc a (2*a), HasDerivAt r (u t) t)
    (hu : ∀ t ∈ Icc a (2*a), HasDerivAt u (w t) t)
    (ode : ∀ t ∈ Icc a (2*a), 0 < r t → w t ≤ -(A/t^6)*r t) :
    ∃ t ∈ Icc a (2*a), r t ≤ -1 := by
  by_contra! h
  have hlen : Real.pi ≤ 4/a*(2*a-a) := by
    rw [show 4/a*(2*a-a)=4 by field_simp; ring]
    exact Real.pi_lt_four.le
  suffices hh : ∃ t ∈ Icc a (2*a), r t ≤ 0 by
    obtain ⟨t,ht,he⟩ := hh
    exact (h t ht).not_ge he
  refine no_pencil (by linarith : a < 2*a) (by positivity) hlen hr hu ?_
  intro t ht
  have ht0 := ha.trans_le ht.1
  have hq : (4/a)^2 ≤ A/t^6 := by
    apply (le_div_iff₀ (by positivity : 0 < t^6)).2
    calc
      _ ≤ (4/a)^2*(2*a)^6 := by gcongr; exact ht.2
      _ = 1024*a^4 := by field_simp; ring
      _ ≤ _ := margin
  exact (ode t ht (h t ht)).trans (mul_le_mul_of_nonneg_right (neg_le_neg hq) (h t ht).le)

theorem reject_comparison {q : ℝ → ℕ → ℝ} {a b : ℕ → ℝ} {F H : ℝ → ℝ} {c : ℝ}
    (hc : c ≠ 0) (hf : Tendsto (fun x => F x/x^3) (𝓝[>] 0) (𝓝 c))
    (hr : Tendsto H (𝓝[>] 0) (𝓝 0)) (hb : Summable b)
    (limit : ∀ i, Tendsto (fun x => q x i) (𝓝[>] 0) (𝓝 (a i)))
    (dom : ∀ᶠ x in 𝓝[>] 0, ∀ i, ‖q x i‖ ≤ b i) :
    Tendsto (fun x => x^6*(4*(H x + ∑' i, q x i)/F x^2)) (𝓝[>] 0)
      (𝓝 (2*(∑' i, a i)/c^2)) := by
  have ht := tendsto_tsum_of_dominated_convergence (f := q) hb limit dom
  have hs : Tendsto (fun x => H x + ∑' i, q x i) (𝓝[>] 0) (𝓝 (∑' i, a i)) := by
    simpa using hr.add ht
  exact affine_limit hc hs hf

theorem reject_persistent {r u w Q : ℝ → ℝ} {A : ℝ} (ha : 0 < A)
    (lim : Tendsto (fun t => t^6*Q t) (𝓝[>] 0) (𝓝 A))
    (evol : ∀ᶠ t in 𝓝[>] 0, HasDerivAt r (u t) t ∧ HasDerivAt u (w t) t ∧
        w t = -Q t*r t) :
    ∀ᶠ a in 𝓝[>] (0:ℝ), ∃ t ∈ Icc a (2*a), r t ≤ -1 := by
  have he := evol.and (lim.eventually (lt_mem_nhds (show A/2 < A by linarith)))
  obtain ⟨d,hd,hs⟩ := mem_nhdsGT_iff_exists_Ioo_subset.mp he
  change 0 < d at hd
  have hx : Tendsto (fun a : ℝ => 1024*a^4) (𝓝[>] 0) (𝓝 0) := by
    simpa using (tendsto_nhdsWithin_of_tendsto_nhds (s := Ioi (0:ℝ))
      (show Tendsto (fun a : ℝ => 1024*a^4) (𝓝 0) (𝓝 (1024*(0:ℝ)^4)) from
        tendsto_const_nhds.mul (tendsto_id.pow 4)))
  filter_upwards [self_mem_nhdsWithin, Ioo_mem_nhdsGT (show 0 < d/2 by linarith),
    hx.eventually (gt_mem_nhds (show 0 < A/2 by linarith))] with a h hy hm
  have h0 : 0 < a := h
  have hall (t : ℝ) (ht : t ∈ Icc a (2*a)) :=
    hs (show t ∈ Ioo 0 d from ⟨h0.trans_le ht.1, by linarith [ht.2,hy.2]⟩)
  refine sixth_power h0 (A := A/2) (le_of_lt hm)
    (fun t ht => (hall t ht).1.1) (fun t ht => (hall t ht).1.2.1) ?_
  intro t ht hp
  rw [(hall t ht).1.2.2]
  apply mul_le_mul_of_nonneg_right _ hp.le
  apply neg_le_neg
  apply (div_le_iff₀' (pow_pos (h0.trans_le ht.1) 6)).2
  exact le_of_lt (hall t ht).2

end Attack
