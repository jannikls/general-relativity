import Seal

noncomputable section
namespace QG.Transport
open MeasureTheory Finset
set_option linter.concreteInstances false
set_option maxHeartbeats 1500000

theorem Arow (L : ℝ) (n : ℕ) :
    ordered false L 0 (n+1) - ordered false L (n+1) 0 =
    Series.seq (fun i => Series.A L (i+1)) n := by
  have e (k : ℕ) : ordered false L k 0 = (-1:ℝ)^k := by
    simp [ordered, jac]
  induction n with
  | zero =>
    norm_num [e, ordered, jac, Series.seq, Series.A, Series.c, sum_range_succ, prod_range_succ]
  | succ n ih =>
    rw [e] at ih
    rw [e, pow_succ]
    have h := Series.ord_first L (n+1)
    rw [← Series.angular, Series.shift] at h
    linarith

theorem Avanish {j n : ℕ} (hj : j%2 = 0) (hn : j ≤ n+1) :
    ordered false (cas j) 0 (n+1) - ordered false (cas j) (n+1) 0 = 0 := by
  rw [Arow, Series.seq]
  apply sum_eq_zero
  intro i hi
  rw [Series.A_binomial hj]
  by_cases h : j/2 < i+1
  · rw [Nat.choose_eq_zero_of_lt h]
    simp
  · have h' : i < n-i := by omega
    simp [Series.c, Nat.choose_eq_zero_of_lt h']

theorem termination {a : Atom} {n : ℕ} (ha : Admiss a) (hn : a.J ≤ n+1) :
    row (diff 0 (n+1)) a = -(inB a * a.x^(n+1)) := by
  unfold row diff inB
  cases hb : a.B
  · have hj : a.J % 2 = 0 := by simpa [hb] using ha.1
    simp [Avanish hj hn]
  · have hj : 4 ≤ a.J := by simpa [hb] using ha.1
    simp [ordered,jac_choose hj,Nat.choose_eq_zero_of_lt (by omega : a.J-4 < n+1)]

theorem tangent {x t : ℝ} (hx : 0 ≤ x) (ht : 0 ≤ t) (n : ℕ) :
    ((n:ℝ)+1)*t^n*x - n*t^(n+1) ≤ x^(n+1) := by
  induction n with
  | zero => simp
  | succ n ih =>
    have h : 0 ≤ (x-t)*(x^(n+1)-t^(n+1)) := by
      rcases le_total x t with h|h
      · exact mul_nonneg_of_nonpos_of_nonpos (sub_nonpos.mpr h)
          (sub_nonpos.mpr (pow_le_pow_left₀ hx h _))
      · exact mul_nonneg (sub_nonneg.mpr h) (sub_nonneg.mpr (pow_le_pow_left₀ ht h _))
    rw [Nat.cast_add,Nat.cast_one]
    rw [pow_succ t (n+1),pow_succ x (n+1)]
    rw [pow_succ t n] at h ih ⊢
    linarith only [h, mul_le_mul_of_nonneg_left ih ht]

theorem exchange_upper {a : Atom} (ha : Admiss a) : exchange a ≤ inB a * a.x := by
  unfold exchange K inB
  cases hb : a.B
  · simp only [Bool.false_eq_true,↓reduceIte,zero_mul]
    exact mul_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr ha.2.1.le) (by unfold cas; positivity)
  · have hj : 4 ≤ a.J := by simpa [hb] using ha.1
    have hu : (4:ℝ) ≤ a.J := by exact_mod_cast hj
    have hv : 20 ≤ cas a.J := by unfold cas; nlinarith
    simp only [↓reduceIte,one_mul]
    exact mul_le_of_le_one_right ha.2.1.le (by linarith)

theorem local_bound {a : Atom} {n : ℕ} {t : ℝ} (ht : 0 ≤ t)
    (ha : Admiss a) (hn : a.J ≤ n+1) :
    ((n:ℝ)+1)*t^n*exchange a - n*t^(n+1)*inB a ≤ -row (diff 0 (n+1)) a := by
  rw [termination ha hn,neg_neg]
  have h := mul_le_mul_of_nonneg_left (exchange_upper ha)
    (show 0 ≤ ((n:ℝ)+1)*t^n by positivity)
  have he := mul_le_mul_of_nonneg_left (tangent ha.2.1.le ht n)
    (show 0 ≤ inB a by unfold inB;split <;> norm_num)
  linarith only [h,he]

variable [MeasurableSpace Atom] {μ : Measure Atom}
theorem residual_floor {p q r h : ℝ} {n : ℕ} (ha : ∀ᵐ a ∂μ, Admiss a)
    (hc : ∀ᵐ a ∂μ, a.J ≤ n+1) (hq : Mean μ exchange q) (hb : Mean μ inB p)
    (hr : Mean μ (row (diff 0 (n+1))) r) (hp : p ≤ 1 - |h|)
    (qpos : 0 < q) (hpos : |h| < 1) :
    (1-|h|)*(q/(1-|h|))^(n+1) ≤ -r := by
  let t := q/(1-|h|)
  have ht : 0 < t := div_pos qpos (sub_pos.mpr hpos)
  have e : q = t*(1-|h|) := (div_mul_cancel₀ _ (sub_pos.mpr hpos).ne').symm
  have u := ((hr.add ((hq.scale (((n:ℝ)+1)*t^n)).sub (hb.scale (n*t^(n+1))))).scale (-1)).nonneg
    (by
      filter_upwards [ha,hc] with a hx hy
      have hh := local_bound ht.le hx hy
      linarith)
  change (1-|h|)*t^(n+1) ≤ -r
  rw [e,pow_succ] at u
  rw [pow_succ]
  linarith only [u,mul_le_mul_of_nonneg_left hp (show 0 ≤ (n:ℝ)*t^n*t by positivity)]

theorem unbounded {p q h : ℝ} {r : ℕ → ℝ} {σ : Atom → ℝ}
    (ha : ∀ᵐ a ∂μ, Admiss a) (one : Mean μ mass 1)
    (hq : Mean μ exchange q) (hb : Mean μ inB p)
    (hs : Mean μ σ h) (sign : ∀ᵐ a ∂μ, |σ a| ≤ 1 - inB a)
    (qpos : 0 < q) (hpos : |h| < 1)
    (rows : ∀ k, 2 ≤ k → Mean μ (row (diff 0 k)) (r k))
    (small : ∀ j : ℕ, ∃ k : ℕ, j ≤ k ∧ -r k < (1-|h|)*(q/(1-|h|))^k)
    (j : ℕ) : 0 < μ {a | j < a.J} := by
  by_contra hzero
  have hj : ∀ᵐ a ∂μ, a.J ≤ j := by
    rw [ae_iff]
    simpa only [not_le] using (nonpos_iff_eq_zero.mp (not_lt.mp hzero))
  obtain ⟨k,hk,hsmall⟩ := small (j+2)
  cases k with
  | zero => omega
  | succ n =>
    have hc : ∀ᵐ a ∂μ, a.J ≤ n+1 :=
      hj.mono fun a h' => h'.trans (by omega)
    exact (not_lt.mpr (residual_floor ha hc hq hb (rows (n+1) (by omega))
      (projected_sign hs hb one sign) qpos hpos)) hsmall

end QG.Transport
#print axioms QG.Transport.unbounded

namespace QG.Transport
open MeasureTheory Finset Filter
set_option linter.concreteInstances false
set_option maxHeartbeats 1500000

theorem row_floor {a : Atom} (ha : Admiss a) (n : ℕ) :
    -1 ≤ row (diff 0 (n+1)) a := by
  unfold row diff
  rw [zero_add]
  cases hb : a.B
  · have hj : a.J % 2 = 0 := by simpa [hb] using ha.1
    rw [Arow]
    exact (by norm_num : (-1:ℝ) ≤ 0).trans
      (mul_nonneg (pow_nonneg ha.2.1.le _) (sum_nonneg fun i _ =>
        mul_nonneg (Series.A_nonneg hj _) (by unfold Series.c; split <;> positivity)))
  · have hj : 4 ≤ a.J := by simpa [hb] using ha.1
    simp [ordered,jac_choose hj]
    have hv := pow_le_one₀ ha.2.1.le ha.2.2 (n:=n+1)
    have hu := pow_nonneg ha.2.1.le (n+1)
    nlinarith [mul_nonneg hu (show (0:ℝ) ≤ (Nat.choose (a.J-4) (n+1):ℝ) *
      Nat.choose (a.J+4+(n+1)) (n+1) by positivity)]

def negRoot (r : ℕ → ℝ) (k : ℕ) : ℝ := (max 0 (-r k)) ^ ((k:ℝ)⁻¹)

theorem tower [MeasurableSpace Atom] {μ : Measure Atom}
    {p q h : ℝ} {r : ℕ → ℝ} {σ : Atom → ℝ}
    (ha : ∀ᵐ a ∂μ, Admiss a) (one : Mean μ mass 1)
    (hq : Mean μ exchange q) (hb : Mean μ inB p)
    (hs : Mean μ σ h) (sign : ∀ᵐ a ∂μ, |σ a| ≤ 1 - inB a)
    (qpos : 0 < q) (hpos : |h| < 1)
    (rows : ∀ k, 2 ≤ k → Mean μ (row (diff 0 k)) (r k))
    (lim : liminf (negRoot r) atTop < q/(1-|h|))
    (j : ℕ) : 0 < μ {a | j < a.J} := by
  apply unbounded ha one hq hb hs sign qpos hpos rows _ j
  have bdd : ∀ᶠ k in atTop, negRoot r k ≤ 1 := by
    filter_upwards [eventually_ge_atTop (2:ℕ)] with k hk
    have low := (one.add (rows k hk)).nonneg (by
      filter_upwards [ha] with a had
      have hh := row_floor had (k-1)
      rw [Nat.sub_add_cancel (by omega : 1 ≤ k)] at hh
      unfold mass
      linarith)
    exact Real.rpow_le_one (le_max_left _ _) (max_le (by norm_num) (by linarith)) (by positivity)
  have he := (isBoundedUnder_of_eventually_le bdd).isCoboundedUnder_ge
  have hn : 0 ≤ liminf (negRoot r) atTop :=
    le_liminf_of_le he (Eventually.of_forall fun k =>
      Real.rpow_nonneg (le_max_left 0 (-r k)) _)
  let t := q/(1-|h|)
  have ht : 0 < t := div_pos qpos (sub_pos.mpr hpos)
  obtain ⟨d,hd,hd'⟩ := exists_between lim
  have hdp := hn.trans hd.le
  have hd1 : d/t < 1 := (div_lt_one ht).mpr hd'
  obtain ⟨m,hm⟩ := exists_pow_lt_of_lt_one (sub_pos.mpr hpos) hd1
  intro i
  obtain ⟨k,hk,hsmall⟩ := frequently_atTop.mp (frequently_lt_of_liminf_lt he hd) (i+m+1)
  have hpow := pow_le_pow_of_le_one (div_nonneg hdp ht.le) hd1.le (by omega : m ≤ k)
  have hdk : d^k < (1-|h|)*t^k := by
    rw [← div_lt_iff₀ (pow_pos ht k), ← div_pow]
    exact hpow.trans_lt hm
  have hkn : k ≠ 0 := by omega
  have hu : 0 ≤ negRoot r k := Real.rpow_nonneg (le_max_left 0 (-r k)) _
  have hx := pow_le_pow_left₀ hu hsmall.le k
  unfold negRoot at hx
  rw [Real.rpow_inv_natCast_pow (le_max_left 0 (-r k)) hkn] at hx
  exact ⟨k,by omega, ((le_max_right _ _).trans hx).trans_lt hdk⟩

end QG.Transport
#print axioms QG.Transport.tower

namespace QG.Transport
open MeasureTheory Finset
set_option linter.concreteInstances false
set_option maxHeartbeats 1500000

theorem signs {n : ℕ} (hn : 3 ≤ n) {a : Atom} (ha : Admiss a)
    (cut : a.B = true → a.J < n+3) :
    tailRow n a ≤ 0 ∧ (tailRow n a = 0 →
    row (diff 0 n) a ≤ 0 ∧ (a.B = true → row (diff 0 n) a < 0)) := by
  have hp := pow_pos ha.2.1 n
  cases hb : a.B
  · have hj : a.J%2 = 0 := by simpa [hb] using ha.1
    have nonneg (k : ℕ) :
        0 ≤ aCoeff a.J (k+2) * (Nat.choose k (n-k-3):ℝ) := by
      unfold aCoeff
      exact mul_nonneg (div_nonneg (mul_nonneg (by positivity)
        (prod_nonneg fun _ _ => by positivity)) (by positivity)) (by positivity)
    simp only [tailRow,hb,Bool.false_eq_true,↓reduceIte,false_implies,and_true]
    refine ⟨mul_nonpos_of_nonneg_of_nonpos hp.le (neg_nonpos.mpr
      (sum_nonneg fun i _ => nonneg i)), fun hz => ?_⟩
    by_cases h : a.J ≤ n
    · have he := termination (n:=n-1) ha (by omega)
      rw [Nat.sub_add_cancel (by omega : 1 ≤ n)] at he
      simp [he,inB,hb]
    · exfalso
      refine (mul_neg_of_pos_of_neg hp (neg_neg_of_pos (sum_pos'
        (fun i _ => nonneg i) ?_))).ne hz
      let k := n/2-1
      refine ⟨k,mem_range.mpr (by unfold k; omega),?_⟩
      have hc := Nat.choose_pos (show n-k-3 ≤ k by unfold k; omega)
      have hd := Nat.choose_pos (show k+2 ≤ a.J/2 by unfold k; omega)
      unfold aCoeff
      exact mul_pos (div_pos (mul_pos (by positivity)
        (prod_pos fun _ _ => by positivity)) (by positivity)) (by positivity)
  · have hj : 4 ≤ a.J := by simpa [hb] using ha.1
    have lt := cut hb
    have h1 : bCoeff a.J (n-1) = 0 := by
      simp [bCoeff,Nat.choose_eq_zero_of_lt (by omega : a.J-4 < n-1)]
    have hd : 0 ≤ bCoeff a.J 1 := by unfold bCoeff; positivity
    have h0 : row (diff 0 n) a < 0 := by
      simp [row,diff,ordered,hb,jac_choose hj,Nat.choose_eq_zero_of_lt (by omega : a.J-4 < n),hp]
    simp only [tailRow,hb,↓reduceIte,h1,zero_sub,true_implies]
    exact ⟨mul_nonpos_of_nonneg_of_nonpos hp.le (neg_nonpos.mpr hd),fun _ => ⟨h0.le,h0⟩⟩

theorem bSpin [MeasurableSpace Atom] {μ : Measure Atom}
    {q h w : ℝ} {N n : ℕ} (H : Joint μ q h w N) (hn : 3 ≤ n) (hu : n ≤ N) :
    0 < μ {a | a.B = true ∧ n+3 ≤ a.J} := by
  by_contra! hzero
  have hc : ∀ᵐ a ∂μ, ¬ (a.B = true ∧ n+3 ≤ a.J) := by
    rw [ae_iff]
    simpa only [not_not] using le_antisymm hzero bot_le
  have hh := (H.support.and hc).mono (fun a h' => signs hn h'.1
    (fun hb => lt_of_not_ge fun hj => h'.2 ⟨hb,hj⟩))
  have hz := (H.tail hn hu).vanish (hh.mono fun _ h' => h'.1)
  have hz' := (H.rows 0 n (by omega) (by omega) (by omega)).vanish
    ((hh.and hz).mono fun _ h' => (h'.1.2 h'.2).1)
  apply H.positive.not_ge
  rw [← H.cubic.value]
  apply integral_nonpos_of_ae
  filter_upwards [hh,hz,hz',H.support] with a hh' h₁ h₂ ha
  have he : a.B ≠ true := fun hb => ((hh'.2 h₁).2 hb).ne h₂
  exact (exchange_upper ha).trans (by simp [inB,he])

end QG.Transport
#print axioms QG.Transport.bSpin
