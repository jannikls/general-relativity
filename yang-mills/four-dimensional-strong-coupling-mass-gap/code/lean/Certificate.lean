import Mathlib

open Finset Metric
namespace YM

theorem deletionStep (z z₀ : ℂ) (a : ℝ) (_ha : 0 ≤ a)
    (h : ‖z - z₀‖ ≤ a * Real.exp (-a) * ‖z₀‖) :
    ‖z₀‖ ≤ Real.exp a * ‖z‖ := by
  have tr := norm_sub_le z (z-z₀)
  rw [sub_sub_cancel] at tr
  have H := mul_le_mul_of_nonneg_left (tr.trans (add_le_add_right h _)) (Real.exp_pos a).le
  have hx : Real.exp a * (‖z‖ + a * Real.exp (-a) * ‖z₀‖) =
      Real.exp a * ‖z‖ + a * ‖z₀‖ := by
    rw [Real.exp_neg]
    field_simp
  rw [hx] at H
  nlinarith [mul_le_mul_of_nonneg_right (Real.add_one_le_exp a) (norm_nonneg z₀)]

theorem attenuation (k n : ℕ) (hn : 1 ≤ n) :
    1 - ((k:ℝ)+2)/(k+2+n) = n/((k:ℝ)+2+n) ∧
      1/((k:ℝ)+2+n) ≤ 1/3 := by
  have h : (1:ℝ) ≤ n := by exact_mod_cast hn
  constructor
  · field_simp
    ring
  · apply one_div_le_one_div_of_le (by norm_num)
    linarith

theorem areaOrDistance (Z : ℂ → ℂ) (r K : ℝ) (nz : ∀ z ∈ closedBall (0 : ℂ) r, Z z ≠ 0)
    (hr : 1 < r) (d : ℕ) (f p : ℂ → ℂ)
    (reg : DiffContOnCl ℂ p (ball 0 r))
    (den : DiffContOnCl ℂ Z (ball 0 r))
    (factor : ∀ z, f z * Z z = z^d * p z)
    (boundary : ∀ z ∈ sphere (0 : ℂ) r, ‖f z‖ ≤ K) :
    ‖f 1‖ * r^d ≤ K := by
  let h := fun z => p z / Z z
  have hd : DiffContOnCl ℂ h (ball 0 r) :=
    ⟨reg.1.div den.1 (fun z hz => nz z (ball_subset_closedBall hz)), reg.2.div den.2 (fun z hz => nz z (closure_ball_subset_closedBall hz))⟩
  have he (z : ℂ) (hz : z ∈ closedBall (0 : ℂ) r) : ‖f z‖ = ‖z‖^d * ‖h z‖ := by
    have e : f z = z^d * h z := by
      unfold h
      rw [← mul_div_assoc]
      exact (eq_div_iff (nz z hz)).mpr (factor z)
    rw [e,norm_mul,norm_pow]
  have hp : 0 < r := by linarith
  have hb : ∀ z ∈ frontier (ball (0 : ℂ) r), ‖h z‖ ≤ K / r^d := by
    rw [frontier_ball (0 : ℂ) (ne_of_gt hp)]
    intro z hz
    have a := boundary z hz
    rw [he z (sphere_subset_closedBall hz), show ‖z‖ = r by simpa [mem_sphere] using hz, mul_comm] at a
    exact (le_div_iff₀ (pow_pos hp d)).mpr a
  have hz : (1 : ℂ) ∈ closure (ball (0 : ℂ) r) :=
    subset_closure (by simpa [mem_ball] using hr)
  have hm := Complex.norm_le_of_forall_mem_frontier_norm_le (isBounded_ball) hd hb hz
  rw [he 1 (closure_ball_subset_closedBall hz), norm_one, one_pow, one_mul]
  exact (le_div_iff₀ (pow_pos hp d)).mp hm

theorem transfer (r C x : ℝ) (hr : 1 < r)
    (decay : ∀ n : ℕ, x^n * r^n ≤ C) : x ≤ 1 / r := by
  have hr0 : 0 < r := by linarith
  apply (le_div_iff₀ hr0).mpr
  by_contra! h
  obtain ⟨n, hn⟩ := pow_unbounded_of_one_lt C h
  rw [mul_pow] at hn
  exact (not_lt_of_ge (decay n)) hn

theorem scale3 (b Z D : ℝ) (hb : 0 ≤ b) (hu : b ≤ 98/100)
    (hZ : 0 < Z) (hd : D ≤ Z) : 0 < Z - b*D := by
  nlinarith

theorem haarSlack (k : ℕ) : (2 : ℝ)^k * 3^(k-1) ≤ 2^(k-1) * (k+1).factorial := by
  cases k with
  | zero => norm_num
  | succ k =>
    simp only [Nat.succ_sub_one]
    induction k with
    | zero => norm_num
    | succ k ih =>
      rw [Nat.factorial_succ (k+1+1), Nat.cast_mul, pow_succ (3 : ℝ), pow_succ (2 : ℝ) (k+1)]
      have a : (3:ℝ) ≤ ↑(k+1+1+1) := by push_cast; linarith
      calc
        _ = 2 * (2^(k+1) * (3 : ℝ)^k) * 3 := by ring
        _ ≤ 2 * (2^k * ((k+1+1).factorial : ℝ)) * ↑(k+1+1+1) :=
          mul_le_mul (by gcongr) a (by norm_num) (by positivity)
        _ = _ := by ring

theorem expUpper (x : ℝ) (h : 0 ≤ x) (h' : x ≤ 1) :
    Real.exp x ≤ 1 + x + x^2/2 + x^3/6 + x^4*5/96 := by
  have a := Real.exp_bound (by rw [abs_of_nonneg h]; exact h') (show 0 < 4 by decide)
  rw [abs_of_nonneg h] at a
  norm_num [Finset.sum_range_succ, Nat.factorial] at a
  linarith [(abs_le.mp a).2]

theorem closeTwo :
    (199495 / 1000000 : ℝ) * (2001/2000) * Real.exp (591/100000) < 20079/100000 := by
  linarith [expUpper (591/100000) (by norm_num) (by norm_num)]

theorem closeThree :
    (2003/2000 : ℝ) * Real.exp (1806/100000) < 102/100 := by
  linarith [expUpper (1806/100000) (by norm_num) (by norm_num)]


theorem besselRatio (b A B : ℝ) (hb : 0 ≤ b) (h : b ≤ 82/100)
    (low : 1 + b^2/8 + b^4/192 ≤ A)
    (high : B ≤ 1 + b^2/12 + b^4/384 + b^6/22000) :
    b * B / (4*A) < 199495/1000000 := by
  let c : ℝ := 82/100
  let L := fun x : ℝ => 1 + x^2/8 + x^4/192
  let H := fun x : ℝ => 1 + x^2/12 + x^4/384 + x^6/22000
  have hc : b ≤ c := h
  have hc1 : c ≤ 1 := by unfold c; norm_num
  have h1 := hc.trans hc1
  have hc0 := hb.trans hc
  have hH : B ≤ H c := by
    refine high.trans ?_
    unfold H
    gcongr
  have hL : b * L c ≤ c * L b := by
    have hu : b*c/8 + b*c*(c^2+c*b+b^2)/192 ≤ 1 := by
      calc
        _ ≤ 1*1/8 + 1*1*((1:ℝ)^2+1*1+1^2)/192 := by gcongr
        _ ≤ _ := by norm_num
    have e := mul_nonneg (sub_nonneg.mpr hc) (sub_nonneg.mpr hu)
    unfold L
    linarith
  have h0 : 0 < L c := by unfold L; positivity
  have ha : 0 < A := lt_of_lt_of_le (by positivity) low
  have hd : c * H c < 199495/1000000 * 4 * L c := by unfold H L c; norm_num
  apply (div_lt_iff₀ (by positivity : 0 < 4*A)).mpr
  apply lt_of_mul_lt_mul_right _ h0.le
  calc
    b * B * L c ≤ b * H c * L c := by gcongr
    _ = b * L c * H c := by ring
    _ ≤ c * A * H c := by
      have hh : 0 ≤ H c := by unfold H; positivity
      exact mul_le_mul_of_nonneg_right (hL.trans (mul_le_mul_of_nonneg_left low hc0)) hh
    _ = c * H c * A := by ring
    _ < (199495/1000000 * 4 * L c) * A := mul_lt_mul_of_pos_right hd ha
    _ = _ := by ring

theorem softCost :
    (488/100000 - 28*(20079/100000 : ℝ)^6) * Real.exp (488/100000) / 3 <
      103/100000 := by
  linarith [expUpper (488/100000) (by norm_num) (by norm_num)]

theorem twoLoads (p a : ℝ) (hp : p ≤ 488/100000) (ha : a ≤ 103/100000) :
    p/2 + p/2 + a ≤ 591/100000 := by linarith

theorem threeLoads (v d : ℝ) (hv : v ≤ 23/10000) (hd : d ≤ 1454/100000) :
    v+d/4+5*d/6 ≤ 1806/100000 := by linarith

theorem visitBound (L V E : ℕ) (h : V ≤ E) (g : E ≤ L) :
    (41/200 : ℝ)^(L-E) * (199495/1000000)^E * (2/3)^(L-V) ≤
      (199495/1000000)^L * (69/100)^(L-V) := by
  rw [show L-V = (L-E)+(E-V) by omega, pow_add, pow_add (69/100 : ℝ)]
  calc
    _ = ((41/200 : ℝ)*(2/3))^(L-E) * (199495/1000000)^E * (2/3)^(E-V) := by
      rw [mul_pow]; ring
    _ ≤ ((199495/1000000 : ℝ)*(69/100))^(L-E) * (199495/1000000)^E *
        (69/100)^(E-V) := by
          exact mul_le_mul
            (mul_le_mul_of_nonneg_right
              (pow_le_pow_left₀ (by norm_num) (by norm_num) _) (by positivity))
            (pow_le_pow_left₀ (by norm_num) (by norm_num) _) (by positivity) (by positivity)
    _ = _ := by
      rw [mul_pow, show (199495/1000000 : ℝ)^L =
        (199495/1000000)^(L-E)*(199495/1000000)^E by rw [← pow_add, Nat.sub_add_cancel g]]
      ring

theorem stepContraction (t c : ℝ) (ht : 0 ≤ t) (hu : t ≤ 20079/100000)
    (hc : c ≤ 994467/1000000) : 5*t*c < 1 := by
  nlinarith [mul_le_mul_of_nonneg_left hc ht]

theorem pathContraction {α : Type} (T : (α → ℝ) → (α → ℝ))
    (mon : ∀ f g, (∀ i, f i ≤ g i) → ∀ i, T f i ≤ T g i)
    (lin : ∀ (c : ℝ), 0 ≤ c → ∀ f i, T (fun j => c * f j) i = c * T f i)
    (v : α → ℝ) (r : ℝ) (hr : 0 ≤ r)
    (h : ∀ i, T v i ≤ r * v i) (n : ℕ) (i : α) :
    T^[n] v i ≤ r^n * v i := by
  induction n generalizing i with
  | zero => simp
  | succ n ih =>
    rw [Function.iterate_succ_apply']
    refine (mon _ _ ih i).trans ?_
    rw [lin _ (pow_nonneg hr n), pow_succ, mul_assoc]
    exact mul_le_mul_of_nonneg_left (h i) (pow_nonneg hr n)

theorem packetRepair (S M p : ℝ) (h : 2*S < 1)
    (bound : S*M ≤ (1-2*S)*p) : S*M/(1-2*S) ≤ p := by
  rw [div_le_iff₀ (by linarith : 0 < 1-2*S), mul_comm p]
  exact bound

theorem slotUpdate (a b c d r y s n m : ℕ) (ha : 1 ≤ a+m)
    (hm : m ≤ c) (hr : r ≤ b) (hs : s ≤ a) (hn : n ≤ y) :
    (a+m-1)+(b-r+y)+2*((c-m)+(d+r))+1+m =
      a+b+2*(c+d)+r+y ∧ s-1 ≤ a+m-1 ∧ n ≤ b-r+y := by omega

theorem pairBudget (n b i : ℕ) (deg : Fin b → ℕ)
    (total : n*i ≤ ∑ j, deg j) (q : ℕ) :
    (2*q+1)*(n*i) ≤ (∑ j, deg j ^ 2) + b*q*(q+1) := by
  have hp (j : Fin b) : (2*q+1)*deg j ≤ deg j ^ 2 + q*(q+1) := by
    rcases le_or_gt (deg j) q with h|h
    · obtain ⟨d,hd⟩ := Nat.exists_eq_add_of_le h
      rw [hd]; nlinarith
    · have h' : q+1 ≤ deg j := h
      obtain ⟨d,hd⟩ := Nat.exists_eq_add_of_le h
      rw [hd]; nlinarith
  have hh := Finset.sum_le_sum (s := Finset.univ) (fun j _ => hp j)
  rw [← Finset.mul_sum, Finset.sum_add_distrib, Finset.sum_const] at hh
  simp only [card_univ, Fintype.card_fin, smul_eq_mul] at hh
  rw [mul_assoc b]
  exact (Nat.mul_le_mul_left _ total).trans hh

theorem retainedFlags (s n : ℕ) :
    (if s-1 ≤ n then n else s-1) = max (s-1) n := by split <;> omega

theorem pinchedRow {α β : Type} (sectors : Finset α) (actions : Finset β)
    (p : α → ℝ) (t : α → β → ℝ) (f : β → ℝ) (C : ℝ)
    (hc : 0 ≤ C) (h : ∀ i ∈ sectors, 0 ≤ p i)
    (hp : ∑ i ∈ sectors, p i ≤ 1)
    (row : ∀ i ∈ sectors, ∑ j ∈ actions, t i j * f j ≤ C) :
    ∑ i ∈ sectors, p i * ∑ j ∈ actions, t i j * f j ≤ C := by
  calc
    _ ≤ ∑ i ∈ sectors, p i * C := by
      exact Finset.sum_le_sum fun i hi => mul_le_mul_of_nonneg_left (row i hi) (h i hi)
    _ = (∑ i ∈ sectors, p i) * C := by rw [Finset.sum_mul]
    _ ≤ C := by simpa using mul_le_mul_of_nonneg_right hp hc

/-- The non-arithmetic hypotheses are a family of normalized polymer
    decompositions and the order and boundary estimates for an insertion. -/
structure Insertion (r K : ℝ) (d : ℕ) where
  Z : ℂ → ℂ
  nz : ∀ z ∈ closedBall (0 : ℂ) r, Z z ≠ 0
  f : ℂ → ℂ
  p : ℂ → ℂ
  reg : DiffContOnCl ℂ p (ball 0 r)
  den : DiffContOnCl ℂ Z (ball 0 r)
  factor : ∀ z, f z * Z z = z^d * p z
  boundary : ∀ z ∈ sphere (0 : ℂ) r, ‖f z‖ ≤ K

theorem clusterConsequences (r K C x : ℝ) (hr : 1 < r)
    (A : ℕ) (loop : Insertion r K A)
    (corr : ∀ n : ℕ, Insertion r C n)
    (eigen : ∀ n : ℕ, ‖(corr n).f 1‖ = x^n) :
    0 < Real.log r ∧ ‖loop.f 1‖ ≤ K * Real.exp (-(A : ℝ) * Real.log r) ∧
      x ≤ Real.exp (-Real.log r) := by
  have hp : 0 < r := by linarith
  refine ⟨Real.log_pos hr, ?_, ?_⟩
  · have H := areaOrDistance loop.Z r K loop.nz hr A loop.f loop.p loop.reg
      loop.den loop.factor loop.boundary
    rw [neg_mul, Real.exp_neg, Real.exp_natCast_mul, Real.exp_log hp, ← div_eq_mul_inv]
    exact (le_div_iff₀ (pow_pos hp A)).mpr H
  · rw [Real.exp_neg, Real.exp_log hp, ← one_div]
    apply transfer r C x hr
    intro n
    have H := areaOrDistance (corr n).Z r C (corr n).nz hr n (corr n).f (corr n).p
      (corr n).reg (corr n).den (corr n).factor (corr n).boundary
    rw [eigen] at H
    exact H

theorem finiteTension (L c P A y : ℝ) (hc : 0 < c)
    (perim : y ≤ Real.exp (-c*P))
    (area : y ≤ Real.exp (10000*P-L*A)) :
    y ≤ Real.exp (-(c*L/(10000+c))*A) := by
  have hp : 0 < 10000+c := by linarith
  have hh : -(c*L/(10000+c))*A = -(c*L*A)/(10000+c) := by ring
  rw [hh]
  by_cases h : P*(10000+c) ≤ L*A
  · apply area.trans
    rw [Real.exp_le_exp, le_div_iff₀ hp]
    linarith
  · apply perim.trans
    rw [Real.exp_le_exp, le_div_iff₀ hp]
    linarith [mul_le_mul_of_nonneg_left (le_of_not_ge h) hc.le]


def ch (p q : ℕ) : ZMod 3 := p + 2*q

theorem fundamentalTriality :
    ch 1 0 + ch 1 0 ≠ 0 ∧ ch 0 1 + ch 0 1 ≠ 0 ∧ ch 1 0 + ch 0 1 = 0 := by
  decide

theorem noFixedTensor {V : Type} [AddCommGroup V] [Module ℂ V]
    (x : V) (w : ℂ) (hw : w^2 ≠ 1) (fixed : (w^2) • x = x) : x = 0 := by
  have hh : (w^2-1) • x = 0 := by rw [sub_smul, one_smul, fixed, sub_self]
  exact (smul_eq_zero.mp hh).resolve_left (sub_ne_zero.mpr hw)

def schur (r t : ℕ × ℕ) : ℕ := if (r.2,r.1) = t then 1 else 0

theorem schurSlots (p q : ℕ) (h : 2 ≤ p+q) :
    schur (1,0) (1,0) = 0 ∧ schur (0,1) (0,1) = 0 ∧ schur (1,0) (0,1) = 1 ∧
    schur (1,0) (p,q) = 0 ∧ schur (0,1) (p,q) = 0 := by
  simp [schur]
  omega

theorem varianceMoment {α : Type} (I : (α → ℝ) → ℝ)
    (pos : ∀ f, (∀ a, 0 ≤ f a) → 0 ≤ I f)
    (w t : α → ℝ) (hw : ∀ a, 0 ≤ w a)
    (Z D E : ℝ) (hZ : 0 < Z)
    (mom : ∀ a : ℝ, I (fun i => w i * (t i-a)^2) = E - 2*a*D + a^2*Z) :
    0 ≤ E*Z-D^2 := by
  have h := pos _ (fun i => mul_nonneg (hw i) (sq_nonneg (t i-D/Z)))
  rw [mom] at h
  have he : (E - 2*(D/Z)*D + (D/Z)^2*Z)*Z = E*Z-D^2 := by field_simp; ring
  rw [← he]
  exact mul_nonneg h hZ.le

theorem varianceMonotone (Z D E : ℝ → ℝ) (B : ℝ)
    (data : ∀ b ∈ Set.Icc (0:ℝ) B, 0 < Z b ∧ 0 ≤ D b ∧ 0 ≤ E b*Z b-(D b)^2 ∧
      HasDerivAt Z (D b) b ∧ HasDerivAt D (E b) b) :
    MonotoneOn (fun b => b * (D b / Z b)) (Set.Icc (0:ℝ) B) := by
  let g := fun b => D b / Z b + b*((E b*Z b-(D b)^2)/(Z b)^2)
  have hd (b : ℝ) (hb : b ∈ Set.Icc (0:ℝ) B) :
      HasDerivAt (fun y => y * (D y / Z y)) (g b) b := by
    obtain ⟨hz,_,_,h1,h2⟩ := data b hb
    simpa [g, sq, Pi.div_def, Pi.mul_def] using
      (hasDerivAt_id' b).mul (h2.div h1 hz.ne')
  apply monotoneOn_of_hasDerivWithinAt_nonneg (f' := g) (convex_Icc 0 B)
  · exact fun b hb => (hd b hb).continuousAt.continuousWithinAt
  · exact fun b hb => (hd b (interior_subset hb)).hasDerivWithinAt
  · intro b hb
    have hu := interior_subset hb
    obtain ⟨hz,hd₀,hv,_,_⟩ := data b hu
    exact add_nonneg (div_nonneg hd₀ hz.le) (mul_nonneg hu.1 (div_nonneg hv (sq_nonneg _)))

theorem endpointScale (Z D : ℝ → ℝ)
    (mono : MonotoneOn (fun b => b * (D b / Z b)) (Set.Icc (0:ℝ) (115/100)))
    (bound : 115/100 * (D (115/100) / Z (115/100)) ≤ 81/1000)
    (b : ℝ) (hb : b ∈ Set.Icc (0:ℝ) (115/100)) (hz : 0 < Z b) :
    0 < Z b - b*D b := by
  have h : b*(D b / Z b) ≤ 81/1000 :=
    (mono hb (Set.right_mem_Icc.mpr (by norm_num)) hb.2).trans bound
  rw [← mul_div_assoc, div_le_iff₀ hz] at h
  linarith

theorem factorialStep (k : ℕ) :
    (2:ℝ)^(k+1)/((k+2).factorial:ℝ) =
    (2:ℝ)^k/((k+1).factorial:ℝ) * (2/(k+2:ℝ)) := by
  rw [Nat.factorial_succ (k+1), Nat.cast_mul, pow_succ]
  push_cast
  field_simp
  ring

theorem jointRepair (s b n j m h p : ℝ) (h1 : 2*s < 1)
    (budget : (n+j+b*h+(s-b)*m)*(1-2*s) + 2*s^2*m ≤ p*(1-2*s)) :
    n+j+b*h+(s-b)*m+s*2*s*m/(1-2*s) ≤ p := by
  rw [← le_sub_iff_add_le', div_le_iff₀ (by linarith : 0 < 1-2*s)]
  linarith

theorem lossBound (a c d K : ℝ)
    (step : a ≤ c + d * K) (budget : c ≤ K*(1-d)) : a ≤ K := by
  linarith

theorem asymptoticArea (r : ℝ) (hr : 1 < r) (A P : ℕ → ℕ)
    (loops : ∀ n : ℕ, Insertion r (Real.exp (10000*(P n : ℝ))) (A n))
    (thin : ∀ ε : ℝ, 0 < ε → ∀ᶠ n in Filter.atTop, 10000*(P n : ℝ) ≤ ε*(A n : ℝ))
    (s : ℝ) (hs : s < Real.log r) :
    ∀ᶠ n in Filter.atTop, ‖(loops n).f 1‖ ≤ Real.exp (-s*(A n : ℝ)) := by
  have hp : 0 < r := by linarith
  filter_upwards [thin (Real.log r-s) (sub_pos.mpr hs)] with n hn
  let L := loops n
  have H := areaOrDistance L.Z r _ L.nz hr _ L.f L.p L.reg L.den L.factor L.boundary
  apply (mul_le_mul_iff_left₀ (pow_pos hp (A n))).mp
  refine H.trans ?_
  rw [← Real.exp_log hp, ← Real.exp_natCast_mul, ← Real.exp_add,
    Real.exp_le_exp]
  linarith

theorem gapRate (r x C : ℝ) (hr : 1 < r) (hx : 0 < x)
    (bound : ∀ n : ℕ, x^n*r^n ≤ C) : Real.log r ≤ -Real.log x := by
  have hp : 0 < r := by linarith
  have h := Real.log_le_log hx (transfer r C x hr bound)
  rw [Real.log_div one_ne_zero hp.ne',Real.log_one] at h
  linarith


theorem threeBudget (A B v : ℝ)
    (ha : A ≤ 3489/1000000) (hb : B ≤ 2942/1000000) (hv : v ≤ 3660/1000000) :
    v+(4*A+2*B)/4+max (3*A+2*B) (4*A+B) ≤ 25518/1000000 := by
  rcases le_total (3*A+2*B) (4*A+B) with h|h
  · rw [max_eq_right h]; linarith
  · rw [max_eq_left h]; linarith

theorem closeThreeEndpoint :
    (10001/10000 : ℝ)*Real.exp (25518/1000000) < 1026/1000 := by
  linarith [expUpper (25518/1000000) (by norm_num) (by norm_num)]


theorem packetBudgetEndpoint :
    (436/100000 - 28*(20128/100000 : ℝ)^6) * Real.exp (436/100000) / 3 <
      837/1000000 := by
  linarith [expUpper (436/100000) (by norm_num) (by norm_num)]

theorem closeTwoEndpoint :
    (200225/1000000 : ℝ)*(20001/20000)*Real.exp (5197/1000000) < 20128/100000 := by
  linarith [expUpper (5197/1000000) (by norm_num) (by norm_num)]

theorem memoryWindow :
    5 * (20128/100000 : ℝ) * (9926/10000) < 1 ∧
    1 < 5 * (2083/10000 : ℝ) * (9926/10000) := by norm_num



theorem besselEndpoint (A B : ℝ)
    (low : 1 + (8232/10000 : ℝ)^2/8 + (8232/10000 : ℝ)^4/192 + (8232/10000 : ℝ)^6/9216 ≤ A)
    (high : B ≤ 1 + (8232/10000 : ℝ)^2/12 + (8232/10000 : ℝ)^4/384 +
      (8232/10000 : ℝ)^6/22000) :
    (8232/10000 : ℝ)*B/(4*A) < 200225/1000000 := by
  have ha : 0 < A := lt_of_lt_of_le (by norm_num) low
  apply (div_lt_iff₀ (by positivity : 0 < 4*A)).mpr
  linarith

theorem computedPacket (s n j l h m : ℝ)
    (hs : 0 ≤ s)
    (hh : 0 ≤ h) (hm : 0 ≤ m)
    (a : s ≤ 125892/1000000) (b : n ≤ 334451/100000000)
    (c : j ≤ 3701/100000000) (d : l ≤ 49595/1000000)
    (e : h ≤ 12356/10000000) (f : m ≤ 78011/10000000)
    (hl' : 49594/1000000 ≤ l) (_hu : 0 ≤ s-327/100000) :
    n + j + (l-327/100000)*h + (s-l)*m +
      (s-327/100000)*2*s*m/(1-2*s) < 436/100000 := by
  have hw : 0 ≤ l-327/100000 := by linarith
  have he : (l-327/100000)*h ≤ (49595/1000000-327/100000 : ℝ)*(12356/10000000) := by
    gcongr
  have hy : (s-l)*m ≤ (125892/1000000-49594/1000000 : ℝ)*(78011/10000000) := by
    apply (mul_le_mul_of_nonneg_right (sub_le_sub a hl') hm).trans
    gcongr
  have hz : (s-327/100000)*2*s*m/(1-2*s) ≤
      (125892/1000000-327/100000 : ℝ)*2*(125892/1000000)*(78011/10000000)/
      (1-2*(125892/1000000)) := by
    have H : 0 < 1-2*s := by linarith
    gcongr
  linarith

end YM
