import Gap
open Real Filter Topology
noncomputable section
namespace YM
set_option maxHeartbeats 800000
variable {k : ℕ}

theorem one_side {a b v : ℂ} {M t u : ℝ} (hM : 0 ≤ M) (htu : t ≤ u)
    (ha : ‖a-v‖ ≤ 2*M*t) (hb : ‖b-v‖ ≤ 2*M*u) : ‖a-b‖ ≤ 4*M*u := by
  calc
    _ ≤ ‖a-v‖ + ‖v-b‖ := by simpa only [dist_eq_norm] using dist_triangle a v b
    _ ≤ _ := by rw [norm_sub_rev v]; nlinarith

/-- Decreasing a longest side by one. The other lengths are at most the old maximum. -/
def LocalChange (E : Box k → ℂ) (C q : ℝ) (N : ℕ) :=
  ∀ v i, N < v i → (∀ j, N ≤ v j ∧ v j ≤ v i) →
    ‖E v - E (Function.update v i (v i - 1))‖ ≤ C*(1-q)*q^(v i - 1)

theorem trim (E : Box k → ℂ) {q C : ℝ} {N n : ℕ}
    (change : LocalChange E C q N) (hn : N ≤ n)
    (v : Box k) (hv : ∀ i, n ≤ v i) :
    ‖E v - E (fun _ => n)‖ ≤ ∑ j, C*(q^n - q^(v j)) := by
  by_cases h : ∀ i, v i = n
  · have eq : v = fun _ => n := funext h
    simp [eq]
  push Not at h
  obtain ⟨a,ha⟩ := h
  have : Nonempty (Fin k) := ⟨a⟩
  obtain ⟨i,hi,top⟩ := Finset.exists_max_image Finset.univ v Finset.univ_nonempty
  have bigger : n < v i := by
    have := top a (Finset.mem_univ _)
    specialize hv a
    omega
  let w := Function.update v i (v i - 1)
  have he : w i = v i - 1 := Function.update_self ..
  have ho : ∀ j, j ≠ i → w j = v j := fun j hji => Function.update_of_ne hji _ _
  have small : ∀ j, n ≤ w j := by
    intro j
    by_cases hji : j = i
    · subst j; omega
    · rw [ho j hji]; exact hv j
  have rest : ∀ f : ℕ → ℝ, (∑ j ∈ Finset.univ.erase i, f (w j)) =
      ∑ j ∈ Finset.univ.erase i, f (v j) := by
    intro f
    apply Finset.sum_congr rfl
    intro j hj
    rw [ho j (Finset.mem_erase.mp hj).1]
  have hw : (∑ j, w j) < ∑ j, v j := by
    apply Finset.sum_lt_sum
    · intro j _
      by_cases hji : j = i
      · subst j; omega
      · rw [ho j hji]
    · exact ⟨i,hi,by omega⟩
  have hc := change v i (by omega) (fun j => ⟨hn.trans (hv j),top j (Finset.mem_univ _)⟩)
  have ih := trim E change hn w small
  calc
    _ ≤ ‖E v - E w‖ + ‖E w - E (fun _ => n)‖ := by simpa only [dist_eq_norm] using dist_triangle (E v) (E w) (E (fun _ => n))
    _ ≤ C*(1-q)*q^(v i - 1) + ∑ j, C*(q^n - q^(w j)) := add_le_add hc ih
    _ = _ := by
      rw [← Finset.sum_erase_add _ (fun j => C*(q^n-q^(w j))) hi,
          ← Finset.sum_erase_add _ (fun j => C*(q^n-q^(v j))) hi,
          rest (fun x => C*(q^n-q^x)),he]
      have hp : q^(v i) = q^(v i - 1)*q := by
        rw [← pow_succ, Nat.sub_add_cancel (by omega : 1 ≤ v i)]
      rw [hp]
      ring
termination_by ∑ j, v j
decreasing_by exact hw

theorem periodic_limit (E : Box k → ℂ) {q C : ℝ} {N : ℕ}
    (hq : 0 ≤ q) (hl : q < 1) (hC : 0 ≤ C) (change : LocalChange E C q N) :
    ∃ z : ℂ, ∀ B : ℕ → Box k, (∀ n, ∀ᶠ j in atTop, ∀ i, n ≤ B j i) →
      Tendsto (fun j => E (B j)) atTop (𝓝 z) := by
  let cube (n : ℕ) := E (fun _ => n)
  have bound : ∀ n ≥ N, ∀ v : Box k, (∀ i, n ≤ v i) →
      dist (E v) (cube n) ≤ (k:ℝ)*C*q^n := by
    intro n hn v hv
    rw [dist_eq_norm]
    apply (trim E change hn v hv).trans
    calc
      _ ≤ ∑ _ : Fin k, C*q^n := by
        apply Finset.sum_le_sum
        intro j _
        exact mul_le_mul_of_nonneg_left (sub_le_self _ (pow_nonneg hq _)) hC
      _ = _ := by simp; ring
  have ht := (tendsto_pow_atTop_nhds_zero_of_lt_one hq hl).const_mul ((k:ℝ)*C)
  rw [mul_zero] at ht
  have hc : CauchySeq cube := by
    apply Metric.cauchySeq_iff'.mpr
    intro ε hε
    obtain ⟨n,hn,hs⟩ := ((eventually_ge_atTop N).and (ht.eventually (gt_mem_nhds hε))).exists
    exact ⟨n,fun m hm => lt_of_le_of_lt (bound n hn (fun _ => m) (fun _ => hm)) hs⟩
  obtain ⟨z,hz⟩ := cauchySeq_tendsto_of_complete hc
  refine ⟨z,?_⟩
  intro B hB
  apply Metric.tendsto_nhds.mpr
  intro ε hε
  have he : 0 < ε/2 := by linarith
  obtain ⟨n,⟨hn,hs⟩,hd⟩ := (((eventually_ge_atTop N).and
    (ht.eventually (gt_mem_nhds he))).and (Metric.tendsto_nhds.mp hz _ he)).exists
  filter_upwards [hB n] with j hj
  exact lt_of_le_of_lt (dist_triangle _ (cube n) _)
    (by linarith [bound n hn _ hj])

theorem thermal {p f c x y z : ℂ} {u V t s : ℝ}
    (identity : p-f = x+y+z) (hx : ‖x‖ ≤ V*t)
    (hy : ‖y‖ ≤ V*s) (hz : ‖z‖ ≤ V*t*u) (hf : ‖f-c‖ ≤ V*u) :
    ‖p-c‖ ≤ V*t + V*(s+t*u+u) := by
  calc
    _ ≤ ‖p-f‖ + ‖f-c‖ := by simpa only [dist_eq_norm] using dist_triangle p f c
    _ ≤ _ := by
      rw [identity]
      linarith [norm_add_le (x+y) z, norm_add_le x y]

theorem decay {A B P : ℕ → ℂ} {a b p : ℂ} {m M N : ℝ} {t : ℕ} {err : ℕ → ℝ}
    (ha : Tendsto A atTop (𝓝 a)) (hb : Tendsto B atTop (𝓝 b))
    (hp : Tendsto P atTop (𝓝 p)) (he : Tendsto err atTop (𝓝 0))
    (finite : ∀ᶠ i in atTop, ‖P i - A i*B i‖ ≤ M*N*exp (-m)^t + err i) :
    ‖p-a*b‖ ≤ M*N*exp (-(t:ℝ)*m) := by
  have h := le_of_tendsto_of_tendsto (hp.sub (ha.mul hb)).norm
    ((tendsto_const_nhds (x := M*N*exp (-m)^t)).add he) finite
  rw [show -(t:ℝ)*m = t*(-m) by ring, Real.exp_natCast_mul]
  simpa using h
end YM
