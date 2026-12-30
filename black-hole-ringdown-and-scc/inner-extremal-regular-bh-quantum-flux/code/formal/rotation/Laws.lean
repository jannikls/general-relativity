import Mathlib

set_option autoImplicit false
set_option maxHeartbeats 800000
noncomputable section
open Filter Set Topology
namespace Interior

def Ray (T A D : ℝ → ℝ) (x : ℝ) : ℝ := 4 * (A x)^2 * T x / (D x)^2
def Order (D : ℝ → ℝ) (p : ℕ) (d : ℝ) : Prop :=
  Tendsto (fun x => D x / x^p) (𝓝[>] 0) (𝓝 d)
def Flat (D : ℝ → ℝ) : Prop := ∀ n : ℕ, Order D n 0
def Faster (G : ℝ → ℝ) : Prop :=
  ∀ n : ℕ, Tendsto (fun x => x^(2*n) * |G x|) (𝓝[>] 0) atTop

theorem affine {T A D : ℝ → ℝ} {a c d : ℝ} {p : ℕ}
    (ht : Tendsto T (𝓝[>] 0) (𝓝 c)) (ha : Tendsto A (𝓝[>] 0) (𝓝 a))
    (hd : Order D p d) (hne : d ≠ 0) :
    Tendsto (fun x => x^(2*p)*Ray T A D x) (𝓝[>] 0) (𝓝 (4*a^2*c/d^2)) := by
  unfold Order at hd
  have h := (((ha.pow 2).const_mul 4).mul ht).div (hd.pow 2) (pow_ne_zero 2 hne)
  apply h.congr'
  filter_upwards with x
  simp only [Ray, Pi.div_apply]
  rw [div_pow, div_div_eq_mul_div, mul_comm 2 p, pow_mul]
  ring

theorem cubic {T A D : ℝ → ℝ} {a c d : ℝ}
    (ht : Tendsto T (𝓝[>] 0) (𝓝 c)) (ha : Tendsto A (𝓝[>] 0) (𝓝 a))
    (hd : Order D 3 d) (hne : d ≠ 0) :
    Tendsto (fun x => x^6*Ray T A D x) (𝓝[>] 0) (𝓝 (4*a^2*c/d^2)) := by
  exact affine ht ha hd hne

theorem rescale (c α : ℝ) (hα : 0 < α) (p : ℕ) (hp : 1 ≤ p) :
    α^(2*p) * (c/α^2) = α^(2*p-2)*c := by
  have e : α^(2*p) = α^(2*p-2)*α^2 := by rw [← pow_add, Nat.sub_add_cancel (by omega)]
  rw [e]
  field_simp

theorem leading_positive {a c d : ℝ} (ha : 0 < a) (hc : 0 < c) (hd : d ≠ 0) :
    0 < 4*a^2*c/d^2 := by
  positivity

theorem plane_excess (p q t X Y U : ℝ)
    (ht : t ≠ 0) (hq : q ≠ 0) (hw : p*(X-Y) = q) :
    p^2/(q*t)*(Y+(1-t)*U) + p =
    p^2/q*((X-U)+(U+(1-t)*Y)/t) := by
  field_simp
  linear_combination -p*t*hw

theorem negative_channel {p q t g X Y : ℝ}
    (hp : p < 0) (hq : q < 0) (ht : t < 0) (hg : g < 0)
    (hx : 0 < X) (hy : 0 ≤ Y) :
    0 < p^2*(g/q*X + Y/(q*t)) := by
  exact mul_pos (sq_pos_of_ne_zero hp.ne)
    (add_pos_of_pos_of_nonneg (mul_pos (div_pos_of_neg_of_neg hg hq) hx)
      (div_nonneg hy (mul_pos_of_neg_of_neg hq ht).le))

theorem all_modes {B : ℕ → ℝ} {L : ℝ} (hs : Summable B)
    (hp : ∀ i, 0 ≤ B i) (hL : 0 < L) (hb : L ≤ B 0) :
    0 < ∑' i, B i := by
  exact hL.trans_le (hb.trans (hs.le_tsum 0 fun i _ => hp i))

theorem comparison {f : ℝ → ℕ → ℝ} {b g : ℕ → ℝ} {H : ℝ → ℝ}
    (hb : Summable b) (h : ∀ i, Tendsto (fun x => f x i) (𝓝[>] 0) (𝓝 (g i)))
    (dom : ∀ᶠ x in 𝓝[>] 0, ∀ i, ‖f x i‖ ≤ b i)
    (hr : Tendsto H (𝓝[>] 0) (𝓝 0)) :
    Tendsto (fun x => H x + ∑' i, f x i) (𝓝[>] 0) (𝓝 (∑' i, g i)) := by
  simpa using hr.add (tendsto_tsum_of_dominated_convergence (f := f) hb h dom)

theorem crossing {I J B : ℝ} (hi : 0 ≤ I) (hb : 0 ≤ B)
    (h1 : I ≤ B+J) (h2 : J^2 ≤ B*I) :
    I ≤ 3*B := by
  nlinarith [sq_nonneg (J-B), mul_nonneg hb (show 0 ≤ B by exact hb)]

theorem exponential {a k : ℝ} (ha : 0 < a) (hk : 0 < k) (n : ℕ) :
    Tendsto (fun x : ℝ => Real.exp (-a * x ^ (-k)) / x^n)
      (𝓝[>] 0) (𝓝 0) := by
  have h := (tendsto_rpow_mul_exp_neg_mul_atTop_nhds_zero ((n : ℝ)/k) a ha).comp
    (tendsto_rpow_neg_nhdsGT_zero (neg_lt_zero.mpr hk))
  apply h.congr'
  filter_upwards [self_mem_nhdsWithin] with x hx
  have hx' : 0 < x := hx
  simp only [Function.comp_apply]
  rw [← Real.rpow_mul hx'.le, show -k * ((n : ℝ)/k) = -(n : ℝ) by field_simp,
    Real.rpow_neg hx'.le, Real.rpow_natCast, div_eq_mul_inv, mul_comm]

theorem flat_model {D : ℝ → ℝ} {a k b : ℝ} (ha : 0 < a) (hk : 0 < k)
    (hd : Tendsto (fun x => D x / Real.exp (-a * x ^ (-k))) (𝓝[>] 0) (𝓝 b)) :
    Flat D := by
  intro n
  unfold Order
  have h := hd.mul (exponential ha hk n)
  rw [mul_zero] at h
  apply h.congr'
  filter_upwards with x
  rw [div_mul_div_comm, mul_comm (D x), mul_div_mul_left _ _ (Real.exp_ne_zero _)]

theorem beyond {T A D : ℝ → ℝ} {a c : ℝ}
    (ht : Tendsto T (𝓝[>] 0) (𝓝 c)) (ha : Tendsto A (𝓝[>] 0) (𝓝 a))
    (hc : c ≠ 0) (ha0 : a ≠ 0) (hd : Flat D) (hne : ∀ᶠ x in 𝓝[>] 0, D x ≠ 0) :
    Faster (Ray T A D) := by
  intro n
  have h : Tendsto (fun x => D x / x^n) (𝓝[>] 0) (𝓝 0) := hd n
  have hh : Tendsto (fun x => (D x / x^n)^2) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.mpr ⟨by simpa using h.pow 2, ?_⟩
    filter_upwards [hne, self_mem_nhdsWithin] with x hx xp
    exact sq_pos_of_ne_zero (div_ne_zero hx (pow_ne_zero n (show 0 < x from xp).ne'))
  have pos : 0 < 4*a^2*|c| := by positivity
  have hm := (((ha.pow 2).const_mul 4).mul ht.abs).pos_mul_atTop pos hh.inv_tendsto_nhdsGT_zero
  apply hm.congr'
  filter_upwards with x
  simp only [Pi.inv_apply, Ray, abs_div, abs_mul, abs_pow, sq_abs,
    abs_of_pos (show (0:ℝ) < 4 by norm_num)]
  rw [div_pow, inv_div, mul_comm 2 n, pow_mul]
  ring

theorem ultra {T A D : ℝ → ℝ} {a c b k g : ℝ}
    (ht : Tendsto T (𝓝[>] 0) (𝓝 c)) (ha : Tendsto A (𝓝[>] 0) (𝓝 a))
    (hc : c ≠ 0) (ha0 : a ≠ 0) (hg : 0 < g) (hk : 0 < k)
    (hf : Tendsto (fun x => D x / Real.exp (-g * x ^ (-k))) (𝓝[>] 0) (𝓝 b))
    (hne : ∀ᶠ x in 𝓝[>] 0, D x ≠ 0) :
    Faster (Ray T A D) := by
  exact beyond ht ha hc ha0 (flat_model hg hk hf) hne

theorem finite_blowup {G : ℝ → ℝ} {c : ℝ} {n : ℕ} (hn : 0 < n) (hc : c ≠ 0)
    (h : Tendsto (fun x => x^n * G x) (𝓝[>] 0) (𝓝 c)) :
    Tendsto (fun x => |G x|) (𝓝[>] 0) atTop := by
  have hx : Tendsto (fun x : ℝ => x^n) (𝓝[>] 0) (𝓝[>] 0) := by
    refine tendsto_nhdsWithin_iff.mpr ⟨?_, ?_⟩
    · simpa [zero_pow hn.ne'] using
        (tendsto_nhdsWithin_of_tendsto_nhds (s := Ioi (0:ℝ))
          (show Tendsto (fun x : ℝ => x^n) (𝓝 0) (𝓝 ((0:ℝ)^n)) from tendsto_id.pow n))
    filter_upwards [self_mem_nhdsWithin] with x hx
    exact pow_pos (show 0 < x from hx) n
  apply (h.abs.pos_mul_atTop (abs_pos.mpr hc) hx.inv_tendsto_nhdsGT_zero).congr'
  filter_upwards [self_mem_nhdsWithin] with x hx
  have hp := pow_pos (show 0 < x from hx) n
  simp only [Pi.inv_apply, abs_mul, abs_of_pos hp]
  field_simp

def Branches (D : ℝ → ℝ) : Prop :=
  (∃ d, d ≠ 0 ∧ Order D 1 d) ∨ (∃ p : ℕ, 2 ≤ p ∧ ∃ d, d ≠ 0 ∧ Order D p d) ∨ Flat D

theorem branches {D : ℝ → ℝ} (h0 : Order D 0 0)
    (jet : ∀ p : ℕ, (∀ j < p, Order D j 0) → ∃ d, Order D p d) :
    Branches D := by
  classical
  by_cases hf : Flat D
  · exact Or.inr (Or.inr hf)
  unfold Flat at hf
  push Not at hf
  let p := Nat.find hf
  have hp : ¬Order D p 0 := Nat.find_spec hf
  have one : 0 < p := Nat.pos_of_ne_zero (fun e => hp (e.symm ▸ h0))
  obtain ⟨d,hd⟩ := jet p fun j hj => by
    by_contra v
    exact (Nat.find_min hf hj) v
  have hn : d ≠ 0 := by intro e; exact hp (e ▸ hd)
  by_cases he : p = 1
  · exact Or.inl ⟨d,hn,he ▸ hd⟩
  exact Or.inr (Or.inl ⟨p,by omega,d,hn,hd⟩)

theorem trichotomy {T A D : ℝ → ℝ} {a c : ℝ}
    (ht : Tendsto T (𝓝[>] 0) (𝓝 c)) (ha : Tendsto A (𝓝[>] 0) (𝓝 a))
    (hc : c ≠ 0) (ha0 : a ≠ 0) (hne : ∀ᶠ x in 𝓝[>] 0, D x ≠ 0)
    (h : Branches D) :
    Tendsto (fun x => |Ray T A D x|) (𝓝[>] 0) atTop := by
  have step (p : ℕ) (hp : 0 < p) (d : ℝ) (hd : d ≠ 0) (he : Order D p d) :
      Tendsto (fun x => |Ray T A D x|) (𝓝[>] 0) atTop :=
    finite_blowup (by omega : 0 < 2*p) (show 4*a^2*c/d^2 ≠ 0 by exact div_ne_zero (mul_ne_zero (mul_ne_zero (by norm_num) (pow_ne_zero 2 ha0)) hc) (pow_ne_zero 2 hd)) (affine ht ha he hd)
  rcases h with ⟨d,hd,he⟩ | ⟨p,hp,d,hd,he⟩ | hf
  · exact step 1 (by decide) d hd he
  · exact step p (by omega) d hd he
  · simpa using beyond ht ha hc ha0 hf hne 0

theorem cancellation (x : ℝ) (h : x ≠ 0) :
    4*x^2/x^2 = 4 := by
  field_simp


theorem lower_order {D : ℝ → ℝ} {d : ℝ} {j p : ℕ} (hj : j < p) (h : Order D p d) :
    Order D j 0 := by
  unfold Order at *
  have hx : Tendsto (fun x : ℝ => x^(p-j)) (𝓝[>] 0) (𝓝 0) := by
    simpa [zero_pow (show p-j ≠ 0 by omega)] using
      (tendsto_nhdsWithin_of_tendsto_nhds (s := Ioi (0:ℝ))
        (show Tendsto (fun x : ℝ => x^(p-j)) (𝓝 0) (𝓝 ((0:ℝ)^(p-j))) from tendsto_id.pow _))
  have hh := h.mul hx
  rw [mul_zero] at hh
  apply hh.congr'
  filter_upwards [self_mem_nhdsWithin] with x hp
  have he : x^p = x^j * x^(p-j) := by rw [← pow_add, Nat.add_sub_of_le hj.le]
  have hc : 0 < x := hp
  rw [he]
  field_simp

theorem unique_order {D : ℝ → ℝ} {a b : ℝ} {j p : ℕ}
    (ha : Order D j a) (hb : Order D p b) (ha0 : a ≠ 0) (hb0 : b ≠ 0) :
    j = p := by
  rcases lt_trichotomy j p with h|h|h
  · exact (ha0 (tendsto_nhds_unique ha (lower_order h hb))).elim
  · exact h
  · exact (hb0 (tendsto_nhds_unique hb (lower_order h ha))).elim

theorem flat_disjoint {D : ℝ → ℝ} {p : ℕ} {a : ℝ}
    (hf : Flat D) (h : Order D p a) :
    a = 0 := by
  exact tendsto_nhds_unique h (hf p)

theorem species {G N S : ℝ} (hb : G*N*S < 100*Real.pi/187)
    (turn : Prop) (necessity : turn → 100*Real.pi/187 ≤ G*N*S) :
    ¬ turn := by
  exact fun h => (necessity h).not_gt hb

theorem trace_test {Candidate : Type} (suite : Set Candidate)
    (vacuum anomaly : Candidate → Prop)
    (hv : ∀ i ∈ suite, ¬ vacuum i) (ha : ∀ i ∈ suite, ¬ anomaly i) :
    ∀ i ∈ suite, ¬(vacuum i ∨ anomaly i) := by
  intro i hi h
  exact h.elim (hv i hi) (ha i hi)

theorem current_obstruction {D : ℝ → ℝ} {M J : ℝ}
    (h : Tendsto D (𝓝[>] 0) (𝓝 0)) (bounded : ∀ᶠ x in 𝓝[>] 0, |J| ≤ |D x| *M) :
    J = 0 := by
  have hh := ge_of_tendsto (f := fun x => |D x| *M) (h.abs.mul_const M) bounded
  exact abs_eq_zero.mp (le_antisymm (by simpa using hh) (abs_nonneg J))

theorem occupation_identity {p q z R A B X : ℝ}
    (hq : q ≠ 0) (ht : 1-z^2 ≠ 0) (hw : p*(A-B) = q) :
    p^2/q*((1-R)*A + ((1+z^2)*(R*A+B)+4*z*X)/(1-z^2)) - p =
      2*p^2/(q*(1-z^2))*(B+z^2*R*A+2*z*X) := by
  field_simp
  linear_combination p*(1-z^2)*hw

theorem transmission_floor {p q R A Y : ℝ} (hp : p < 0) (hq : q < 0) (hR : 1 < R)
    (hA : q/p ≤ A) (hY : 0 ≤ Y) :
    |p| *(R-1) ≤ p^2*((1-R)/q*A + Y) := by
  have hg := div_pos_of_neg_of_neg (sub_neg.mpr hR) hq
  have h := mul_le_mul_of_nonneg_left hA hg.le
  calc
    _ = p^2*((1-R)/q*(q/p)) := by rw [abs_of_neg hp]; field_simp [hq.ne, hp.ne]; ring
    _ ≤ _ := mul_le_mul_of_nonneg_left (h.trans (le_add_of_nonneg_right hY)) (sq_nonneg p)

theorem at_latitude {C B U W s : ℝ} (hB : 0 < B) (hU : 0 ≤ U) (hW : 0 ≤ W)
    (h : C = B+U*s^2+W) :
    0 < C := by
  rw [h]
  positivity

theorem fixed_scale {T F : ℝ → ℝ} {b : ℝ}
    (hf : ∀ᶠ x in 𝓝[>] 0, F x ≠ 0) :
    (∀ᶠ x in 𝓝[>] 0, |4*T x/(F x)^2| ≤ b) ↔
      (∀ᶠ x in 𝓝[>] 0, 4*|T x| ≤ b*(F x)^2) := by
  apply eventually_congr
  filter_upwards [hf] with x hx
  rw [abs_div, abs_mul, abs_of_pos (by norm_num : (0:ℝ) < 4), abs_of_pos (sq_pos_of_ne_zero hx),
    div_le_iff₀ (sq_pos_of_ne_zero hx)]

end Interior
