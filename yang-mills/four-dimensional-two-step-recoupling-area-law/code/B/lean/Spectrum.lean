import Moments
open Real Filter Topology
noncomputable section
namespace YM
set_option maxHeartbeats 1500000
variable {ι : Type}

structure Spectrum (x : ι → ℝ) (u v : ℝ) : Prop where
  nn : ∀ i, 0 ≤ x i
  cap : ∀ i, x i ≤ 1
  first : HasSum x u
  second : HasSum (fun i => x i ^ 2) v

theorem moment_bounds {x : ι → ℝ} {u v : ℝ} (h : Spectrum x u v) :
    0 ≤ u ∧ 0 ≤ v ∧ v ≤ u ∧ v ≤ u^2 := by
  refine ⟨h.first.nonneg h.nn, h.second.nonneg (fun _ => sq_nonneg _), ?_, ?_⟩
  · exact hasSum_le (fun i => by nlinarith [h.nn i, h.cap i]) h.second h.first
  · rw [sq]
    exact hasSum_le (fun i => by
      have hi := le_hasSum h.first i (fun j _ => h.nn j)
      nlinarith [h.nn i]) h.second (h.first.mul_right u)

theorem pairs_shrink {x y : ι → ℝ} {u v w z a : ℝ}
    (h : Spectrum x u v) (g : Spectrum y w z) (ha : 0 ≤ a) (hc : a ≤ 1)
    (bound : ∀ i, y i ≤ a*x i) :
    2*w+w^2-z ≤ a*(2*u+u^2-v) := by
  have sm : w ≤ a*u := hasSum_le bound g.first (h.first.mul_left a)
  have hy : ∀ i, y i ≤ x i := fun i =>
    (bound i).trans (mul_le_of_le_one_left (h.nn i) hc)
  have hz : w*w-z ≤ a*(u*u-v) := by
    refine hasSum_le ?_ ((g.first.mul_right w).sub g.second)
      (((h.first.mul_right u).sub h.second).mul_left a)
    intro i
    have hh := le_hasSum (h.first.sub g.first) i (fun j _ => sub_nonneg.mpr (hy j))
    have hg := le_hasSum g.first i (fun j _ => g.nn j)
    change y i*w-y i^2 ≤ a*(x i*u-x i^2)
    have hm := mul_le_mul (bound i) (show w-y i ≤ u-x i by linarith)
      (sub_nonneg.mpr hg) (mul_nonneg ha (h.nn i))
    linarith
  linarith

theorem spectral_moments {x : ι → ℝ} {u v w z q r : ℝ}
    (h : Spectrum x u v) (g : Spectrum (fun i => x i ^ q) w z)
    (hr : 0 < r) (hc : r ≤ 1/4) (hq : 1 ≤ q) (hu : u ≤ r) :
    (1+v)/(1+z) ≤ (1+r^2)/(1+(r^q)^2) := by
  have eq (a : ℝ) (ha : 0 ≤ a) : a^((2*q-1)+1) = (a^q)^2 := by
    rw [show (2*q-1)+1=q*(↑(2:ℕ):ℝ) by push_cast; ring, rpow_mul_natCast ha]
  have sums : HasSum (fun i => x i^((2*q-1)+1)) z := by
    simpa only [fun i => eq (x i) (h.nn i)] using g.second
  have e := common_ratio x hr hc (show 1 ≤ 2*q-1 by linarith) h.nn (fun s =>
    (h.first.summable.sum_le_tsum s (fun j _ => h.nn j)).trans
      (h.first.tsum_eq.le.trans hu)) h.second.summable sums.summable
  rw [h.second.tsum_eq,sums.tsum_eq,eq r hr.le] at e
  exact (div_le_iff₀ (by linarith [(moment_bounds g).2.1])).mpr e

theorem spectrum_time {x : ι → ℝ} {u v w z q r : ℝ}
    (h : Spectrum x u v) (g : Spectrum (fun i => x i ^ q) w z)
    (hr : 0 < r) (hc : r ≤ 1/4) (hq : 1 ≤ q) :
    PowerData ((1+u)^2/(1+v)) ((1+w)^2/(1+z)) r (r^q) := by
  obtain ⟨hu,hv,h1,h2⟩ := moment_bounds h
  have hz := (moment_bounds g).2.1
  have ha := rpow_nonneg hr.le (q-1)
  have eq (b : ℝ) (hb : 0 ≤ b) : b^(q-1)*b = b^q := by
    have he := rpow_add_of_nonneg hb (sub_nonneg.mpr hq) (zero_le_one' ℝ)
    rw [sub_add_cancel, rpow_one] at he
    exact he.symm
  refine ⟨2*u+u^2-v, 2*w+w^2-z, v,z,r^(q-1),ha,hv,hz,?_,?_,?_,(eq r hr.le).le⟩
  · field_simp
    ring
  · field_simp
    ring
  intro small
  have su := purity hr.le hc hu hv h1 h2 small
  constructor
  · apply pairs_shrink h g ha (rpow_le_one hr.le (by linarith) (by linarith))
    intro i
    exact (eq (x i) (h.nn i)).symm.le.trans (mul_le_mul_of_nonneg_right
      (rpow_le_rpow (h.nn i) ((le_hasSum h.first i (fun j _ => h.nn j)).trans su)
        (sub_nonneg.mpr hq)) (h.nn i))
  · rw [eq r hr.le]
    exact (div_le_div_iff₀ (by positivity) (by positivity)).mp
      (spectral_moments h g hr hc hq su)

theorem trace_growth {a : ι → ℝ} {S T q : ℝ} (ha : ∀ i, 0 ≤ a i)
    (hs : HasSum a S) (ht : HasSum (fun i => a i ^ q) T) (hq : 1 ≤ q) :
    T ≤ S ^ q := by
  have eq (b : ℝ) (hb : 0 ≤ b) : b^(q-1)*b = b^q := by
    have e := rpow_add_of_nonneg hb (sub_nonneg.mpr hq) (zero_le_one' ℝ)
    rw [sub_add_cancel, rpow_one] at e
    exact e.symm
  rw [← eq S (hs.nonneg ha)]
  exact hasSum_le (fun i => (eq (a i) (ha i)).symm.le.trans
    (mul_le_mul_of_nonneg_right
      (rpow_le_rpow (ha i) (le_hasSum hs i (fun j _ => ha j)) (sub_nonneg.mpr hq))
      (ha i))) ht (hs.mul_left _)

theorem spectrum_rotate {x y : ι → ℝ} {u v w z q r R S T L next : ℝ}
    (h : Spectrum x u v) (g : Spectrum (fun i => x i ^ q) w z)
    (hr : 0 < r) (hc : r ≤ 1/4) (hq : 1 ≤ q)
    (hy : ∀ i, 0 ≤ y i) (hs : HasSum y S) (ht : HasSum (fun i => y i ^ q) T)
    (hS : 0 < S) (hT : 0 < T)
    (oldTrace : log S = L + log (1+u))
    (newTrace : log next = 2*log T - (2*q*L+log (1+z)))
    (budget : 2*q*log (1+r)-log (1+r^(2*q)) ≤ log (ratio R)) :
    Rotation ((1+u)^2/(1+v)) next r R := by
  obtain ⟨hu,hv,h1,h2⟩ := moment_bounds h
  have hz := (moment_bounds g).2.1
  refine ⟨log T,log S,L,log (1+u),log (1+v), log (1+z),q,hq,?_,oldTrace,?_,
    newTrace,?_,budget⟩
  · have hh := log_le_log hT (trace_growth hy hs ht hq)
    rwa [log_rpow hS] at hh
  · rw [log_div (by positivity) (by positivity),log_pow]
    norm_num
  intro small
  have su := purity hr.le hc hu hv h1 h2 small
  constructor
  · apply log_le_log (by positivity)
    nlinarith
  · have hh := log_le_log (by positivity) (spectral_moments h g hr hc hq su)
    rw [log_div (by positivity) (by positivity),log_div (by positivity) (by positivity)] at hh
    rw [show 2*q=q*(↑(2:ℕ):ℝ) by push_cast; ring, rpow_mul_natCast hr.le]
    exact hh


variable {k : ℕ}

def defect (u v : ℝ) : ℝ := (1+u)^2/(1+v)

/-- Normalized excited eigenvalues, their two trace sums, and a trace identity
    read along the side being released. The auxiliary spectrum y includes its vacuum. -/
structure TraceFamily (k : ℕ) (ι : Type) where
  x : Box k → ι → ℝ
  u : ℕ → Box k → ℝ
  v : ℕ → Box k → ℝ
  r : ℕ → ℕ → ℝ
  radii : ∀ n j, 0 < r n j ∧ r n j ≤ 1/4
  pos : ∀ n a, 0 ≤ u n a ∧ 0 ≤ v n a
  sums : ∀ n ≥ 2, ∀ a, Spectrum (fun i => (x a i)^n) (u n a) (v n a)
  nonneg : ∀ a i, 0 ≤ x a i
  start : defect (u 2 (fun _ => 4)) (v 2 (fun _ => 4)) ≤ ratio (r 2 0)
  next : ∀ n ≥ 2, (r n k)^(((n:ℝ)+1)/n) ≤ r (n+1) 0
  side : ∀ n ≥ 2, ∀ j < k, ∀ b, fits (n+1) b → ∀ i,
    let a := Function.update b i (min (b i) (2*n))
    ∃ (y : ι → ℝ) (q w z S T L : ℝ), 1 ≤ q ∧
      Spectrum (fun l => ((x a l)^n)^q) w z ∧
      (∀ l, 0 ≤ y l) ∧ HasSum y S ∧ HasSum (fun l => y l ^ q) T ∧
      0 < S ∧ 0 < T ∧ log S = L + log (1+u n a) ∧
      log (defect (u n b) (v n b)) = 2*log T - (2*q*L+log (1+z)) ∧
      2*q*log (1+r n j)-log (1+(r n j)^(2*q)) ≤ log (ratio (r n (j+1)))

theorem family_time (A : TraceFamily k ι) (n : ℕ) (hn : 2 ≤ n) (a : Box k) :
    PowerData (defect (A.u n a) (A.v n a)) (defect (A.u (n+1) a) (A.v (n+1) a))
      (A.r n k) (A.r (n+1) 0) := by
  let q : ℝ := ((n:ℝ)+1)/n
  have hn' : 0 < (n:ℝ) := by exact_mod_cast (by omega : 0 < n)
  have hq : 1 ≤ q := by unfold q; rw [le_div_iff₀ hn']; linarith
  have eq : (fun i => ((A.x a i)^n)^q) = (fun i => (A.x a i)^(n+1)) := by
    funext i
    rw [← rpow_natCast_mul (A.nonneg a i),show (n:ℝ)*q = ↑(n+1:ℕ) by
      unfold q
      push_cast
      field_simp, rpow_natCast]
  have sums := A.sums (n+1) (by omega) a
  rw [← eq] at sums
  obtain ⟨x,y,v,w,s,h1,h2,h3,h4,h5,h6,h7⟩ :=
    spectrum_time (A.sums n hn a) sums (A.radii n k).1 (A.radii n k).2 hq
  exact ⟨x,y,v,w,s,h1,h2,h3,h4,h5,h6,h7.trans (A.next n hn)⟩

def TraceFamily.evidence (A : TraceFamily k ι) : Evidence k where
  E n a := defect (A.u n a) (A.v n a)
  r := A.r
  positive n a := by
    obtain ⟨hu,hv⟩ := A.pos n a
    unfold defect
    positivity
  small n j := ⟨(A.radii n j).1.le,(A.radii n j).2⟩
  seed := A.start
  sides n hn j hj b hb i := by
    obtain ⟨y,q,w,z,S,T,L,hq,g,hy,hs,ht,hS,hT,old,new,budget⟩ :=
      A.side n hn j hj b hb i
    exact spectrum_rotate (A.sums n hn _) g (A.radii n j).1 (A.radii n j).2
      hq hy hs ht hS hT old new budget
  time n hn a _ := family_time A n hn a

theorem family_gap (A : TraceFamily k ι) (m : ℝ) (a : Box k)
    (sides : ∀ i, 4 ≤ a i) (rates : ∀ n ≥ 2, A.r n 0 ≤ exp (-m)^n) (i : ι) :
    A.x a i ≤ exp (-m) := by
  apply periodic_gap A.evidence a sides (A.nonneg a i) rates
  intro n hn
  have h := A.sums n hn a
  obtain ⟨hu,hv,h1,h2⟩ := moment_bounds h
  exact ⟨_,_,hu,hv,h1,h2,rfl,le_hasSum h.first i (fun j _ => h.nn j)⟩


theorem family_trace (A : TraceFamily k ι) (m : ℝ)
    (rates : ∀ n ≥ 2, A.r n 0 ≤ exp (-m)^n) (n : ℕ) (hn : 2 ≤ n)
    (a : Box k) (ha : fits n a) : A.u n a ≤ exp (-m)^n := by
  obtain ⟨hu,hv,h1,h2⟩ := moment_bounds (A.sums n hn a)
  exact trace_bound A.evidence.window hn ha hu hv h1 h2 rfl
    (A.radii n 0).1.le (A.radii n 0).2 (rates n hn)

theorem trace_insert {x : ι → ℝ} {a : ι → ℂ} {u M : ℝ} {z : ℂ}
    (hx : ∀ i, 0 ≤ x i) (hs : HasSum x u)
    (ha : ∀ i, ‖a i‖ ≤ M) (ht : HasSum (fun i => (x i:ℂ)*a i) z) :
    ‖z‖ ≤ u*M := by
  apply le_of_tendsto_of_tendsto ht.norm (hs.mul_right M)
  filter_upwards with s
  apply (norm_sum_le _ _).trans
  apply Finset.sum_le_sum
  intro i _
  rw [norm_mul,Complex.norm_real,Real.norm_of_nonneg (hx i)]
  exact mul_le_mul_of_nonneg_left (ha i) (hx i)

theorem slab_estimate (A : TraceFamily k ι) (m M : ℝ)
    (rates : ∀ n ≥ 2, A.r n 0 ≤ exp (-m)^n) (hm : 0 < m)
    (n L : ℕ) (hn : 2 ≤ n) (hl : n ≤ L) (a : Box k) (ha : fits n a)
    (E z t : ℂ) (v : ι → ℂ) (hz : ‖z‖ ≤ M) (hv : ∀ i, ‖v i‖ ≤ M)
    (hs : HasSum (fun i => ((A.x a i ^ n : ℝ):ℂ)*v i) t)
    (repr : E * (1+(A.u L a:ℂ)) = z+t) :
    ‖E-z‖ ≤ 2*M*exp (-m)^n := by
  have hvv : fits L a := fun i => ⟨(ha i).1, (ha i).2.trans (by omega)⟩
  have ht := trace_insert (A.sums n hn a).nn (A.sums n hn a).first hv hs
  have hM := (norm_nonneg z).trans hz
  have hu := (A.pos L a).1
  have ht' := ht.trans (mul_le_mul_of_nonneg_right (family_trace A m rates n hn a ha) hM)
  have he : A.u L a ≤ exp (-m)^n := (family_trace A m rates L (hn.trans hl) a hvv).trans
    (pow_le_pow_of_le_one (exp_pos _).le (exp_le_one_iff.mpr (by linarith)) hl)
  have h1 : 1 ≤ ‖1+(A.u L a:ℂ)‖ := by
    rw [← Complex.ofReal_one,← Complex.ofReal_add, Complex.norm_real,
        Real.norm_of_nonneg (by positivity)]
    linarith
  calc
    ‖E-z‖ ≤ ‖E-z‖ * ‖1+(A.u L a:ℂ)‖ := le_mul_of_one_le_right (norm_nonneg _) h1
    _ = ‖t-z*(A.u L a:ℂ)‖ := by rw [← norm_mul,sub_mul,repr]; ring_nf
    _ ≤ ‖t‖ + ‖z*(A.u L a:ℂ)‖ := norm_sub_le _ _
    _ ≤ 2*M*exp (-m)^n := by
      rw [norm_mul,Complex.norm_real,Real.norm_of_nonneg hu]
      linarith [mul_le_mul hz he hu hM]


/-- The diagonal matrix elements of the insertion are fixed when the time length
    varies and the transverse slice stays the same. -/
def SlabData (A : TraceFamily k ι) (E : Box (k+1) → ℂ) (M : ℝ) (a : ℕ) : Prop :=
  ∀ (i : Fin (k+1)) (s : Box k), ∃ (z : ℂ) (v : ι → ℂ), ‖z‖ ≤ M ∧ (∀ j, ‖v j‖ ≤ M) ∧
  ∀ b : Box (k+1), (∀ j, b (i.succAbove j) = s j) → 2*a+4 ≤ b i →
    ∃ t : ℂ, HasSum (fun j => ((A.x s j ^ (b i-a) : ℝ):ℂ)*v j) t ∧
      E b * (1+(A.u (b i) s:ℂ)) = z+t

theorem family_limit (A : TraceFamily k ι) (E : Box (k+1) → ℂ) (m M : ℝ) (a : ℕ)
    (rates : ∀ n ≥ 2, A.r n 0 ≤ exp (-m)^n) (hm : 0 < m) (hM : 0 ≤ M)
    (data : SlabData A E M a) :
    ∃ z : ℂ, ∀ B : ℕ → Box (k+1), (∀ n, ∀ᶠ j in atTop, ∀ i, n ≤ B j i) →
      Tendsto (fun j => E (B j)) atTop (𝓝 z) := by
  apply from_vacuum (a := a) (N := 2*a+4) hM (exp_pos (-m))
    (exp_lt_one_iff.mpr (by linarith)) le_rfl
  intro b i hi h
  let s : Box k := fun j => b (i.succAbove j)
  let c := Function.update b i (b i - 1)
  have hc : c i = b i - 1 := Function.update_self _ _ _
  obtain ⟨z,v,hz,hv,rep⟩ := data i s
  have hh (d : Box (k+1)) (hd : ∀ j, d (i.succAbove j) = s j)
      (hl : b i - 1 ≤ d i) : ‖E d-z‖ ≤ 2*M*exp (-m)^(d i - a) := by
    obtain ⟨t,hs,eq⟩ := rep d hd (by omega)
    apply slab_estimate A m M rates hm (d i - a) (d i) (by omega) (by omega) s _
      (E d) z t v hz hv hs eq
    intro j
    have hu := h (i.succAbove j)
    unfold s
    omega
  refine ⟨z,hh b (fun _ => rfl) (by omega),?_⟩
  have he : ∀ j, c (i.succAbove j) = s j := fun j =>
    Function.update_of_ne (i.succAbove_ne j) _ _
  simpa only [hc] using hh c he hc.ge

end YM
