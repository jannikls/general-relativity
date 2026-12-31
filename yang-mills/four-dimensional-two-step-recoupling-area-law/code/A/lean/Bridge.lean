import Limit
open Real Filter Topology
noncomputable section
namespace YM
set_option maxHeartbeats 800000

/-- Scalar inequalities supplied by rotating one transverse side into time.
    G is log Z(n,2n,...) and L the corresponding log vacuum contribution. -/
def Rotation (old next r R : ℝ) : Prop :=
  ∃ F G L u v z q : ℝ, 1 ≤ q ∧ F ≤ q*G ∧ G = L+u ∧
  log old = 2*u-v ∧ log next = 2*F-(2*q*L+z) ∧
  (old ≤ ratio r → v ≤ log (1+r^2) ∧ v-z ≤ log (1+r^2)-log (1+r^(2*q))) ∧
  2*q*log (1+r)-log (1+r^(2*q)) ≤ log (ratio R)

def PowerData (old next r R : ℝ) : Prop :=
  ∃ w w' v v' a : ℝ, 0 ≤ a ∧ 0 ≤ v ∧ 0 ≤ v' ∧
  old = 1+w/(1+v) ∧ next = 1+w'/(1+v') ∧
  (old ≤ ratio r → w' ≤ a*w ∧ (1+v)*(1+(a*r)^2) ≤ (1+r^2)*(1+v')) ∧ a*r ≤ R

theorem rotate_bound {old next r R : ℝ} (hr : 0 ≤ r)
    (hR : 0 ≤ R) (ho : 0 < old) (hn : 0 < next) (data : Rotation old next r R)
    (h : old ≤ ratio r) : next ≤ ratio R := by
  obtain ⟨F,G,L,u,v,z,q,hq,hF,hG,h1,h2,hs,hh⟩ := data
  have ht := log_le_log ho h
  rw [h1,ratio,log_div (by positivity) (by positivity),log_pow] at ht
  norm_num at ht
  apply (log_le_log_iff hn (show 0 < ratio R by unfold ratio; positivity)).mp
  rw [h2]
  exact (transverse hq hF hG (sub_le_iff_le_add.mpr ht) (hs h).1 (hs h).2).trans hh

theorem power_bound {old next r R : ℝ} (hr : 0 ≤ r) (hc : R ≤ 1)
    (data : PowerData old next r R) (h : old ≤ ratio r) : next ≤ ratio R := by
  obtain ⟨w,w',v,v',a,ha,hv,hv',he,he',hc',hR⟩ := data
  obtain ⟨pairs,common⟩ := hc' h
  rw [he] at h
  rw [he']
  exact (time_step ha hr hv hv' pairs common h).trans (ratio_mono (by positivity) hR hc)

variable {k : ℕ}
structure Evidence (k : ℕ) where
  E : ℕ → Box k → ℝ
  r : ℕ → ℕ → ℝ
  positive : ∀ n v, 0 < E n v
  small : ∀ n j, 0 ≤ r n j ∧ r n j ≤ 1/4
  seed : E 2 (fun _ => 4) ≤ ratio (r 2 0)
  sides : ∀ n ≥ 2, ∀ j < k, ∀ v, fits (n+1) v → ∀ i,
    Rotation (E n (Function.update v i (min (v i) (2*n)))) (E n v) (r n j) (r n (j+1))
  time : ∀ n ≥ 2, ∀ v, fits (n+1) v →
    PowerData (E n v) (E (n+1) v) (r n k) (r (n+1) 0)

def Evidence.window (S : Evidence k) : Window k where
  E := S.E
  r := S.r
  seed := S.seed
  lift_side n hn j hj v hv i :=
    rotate_bound (S.small n j).1 (S.small n (j+1)).1 (S.positive _ _) (S.positive _ _)
      (S.sides n hn j hj v hv i)
  advance n hn v hv := power_bound (S.small n k).1
    ((S.small (n+1) 0).2.trans (by norm_num)) (S.time n hn v hv)

theorem periodic_gap (S : Evidence k) {m : ℝ} (v : Box k)
    (sides : ∀ i, 4 ≤ v i) {x : ℝ} (hx : 0 ≤ x)
    (cert : ∀ n ≥ 2, S.r n 0 ≤ exp (-m)^n)
    (moments : ∀ n ≥ 2, ∃ u z : ℝ, 0 ≤ u ∧ 0 ≤ z ∧ z ≤ u ∧ z ≤ u^2 ∧
      S.E n v = (1+u)^2/(1+z) ∧ x^n ≤ u) : x ≤ exp (-m) := by
  let n := 2 + Finset.univ.sup v
  have hn : 2 ≤ n := by omega
  have hv : fits n v := by
    intro i
    have := Finset.le_sup (f := v) (Finset.mem_univ i)
    exact ⟨sides i,by omega⟩
  obtain ⟨u,z,hu,hz,h1,h2,ht,hx'⟩ := moments n hn
  exact spectral_gap hn hx hx' (trace_bound S.window hn hv hu hz h1 h2 ht
    (S.small n 0).1 (S.small n 0).2 (cert n hn))

theorem clip_ratio {A B D : ℝ} (ha : 0 ≤ A) (hb : 0 < B) (hd : B ≤ D) :
    A/D ≤ A/B := div_le_div_of_nonneg_left ha hb hd

theorem support_order {x y : ℝ} (hx : 0 ≤ x) (hxy : x ≤ y) {a b : ℕ}
    (hab : a ≤ b) (hy : y ≤ 1) : x^b ≤ y^a :=
  (pow_le_pow_left₀ hx hxy b).trans (pow_le_pow_of_le_one (hx.trans hxy) hy hab)

theorem exp_tail {q : ℝ} (h : 0 ≤ q) (hl : q < 1) (k : ℕ) :
    Tendsto (fun n : ℕ => q^(n-k)) atTop (𝓝 0) :=
  (tendsto_pow_atTop_nhds_zero_of_lt_one h hl).comp (tendsto_sub_atTop_nat k)

theorem cell_join {a b c t : ℝ} (f : ℝ → ℝ) (left : ∀ x ∈ Set.Icc a b, f x ≤ t)
    (right : ∀ x ∈ Set.Icc b c, f x ≤ t) : ∀ x ∈ Set.Icc a c, f x ≤ t := by
  rintro x ⟨hx,hy⟩
  rcases le_total x b with h | h
  · exact left x ⟨hx,h⟩
  · exact right x ⟨h,hy⟩
end YM
