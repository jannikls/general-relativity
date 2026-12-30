module
public import Coverage.Refined
public import Coverage.Growth
public import Coverage.Cone
public import Coverage.Archive

/-! Integer tests for the doubled-disk refinement and phase correction.
The matrix bound uses a common denominator for the coefficient and Taylor
remainders. The phase correction uses the actual outer radius. -/
@[expose] public section
namespace Coverage
open ModeBounds Reduction Contours

def improves (g : Chart) (n t u h : ℕ) : Bool := decide (
  2 ≤ g.p ∧ 0 < t ∧ t ≤ g.k ∧
  n * (2^(u+g.p*g.k+g.p*t) + 2^(1+g.b+t+g.p*g.k) +
    2^(1+g.b+t+g.p*t)) < 2^(h+g.p*g.k+g.p*t))

variable {g : Chart} {n t u h : ℕ}

theorem improves_bound (hit : improves g n t u h = true)
    {f : ℂ → ℂ} (hf : LocalBound f g)
    {ω z : ℂ} (hω : IsPrimitiveRoot ω g.k) (hz : ‖z‖ ≤ 2)
    (ha : ∑ j ∈ Finset.range t,
        ‖fourier ω g.k (fun i ↦ f (ω^i)) j‖ * 2^j ≤ (2:ℝ)^u) :
    (n:ℝ) * ‖f z‖ < (2:ℝ)^h := by
  obtain ⟨hp,ht,htk,hb⟩ := of_decide_eq_true hit
  apply lt_of_le_of_lt (mul_le_mul_of_nonneg_left (doubled_disk hf
    (ht.trans_le htk) hp hω htk hz ha) (Nat.cast_nonneg n))
  have hs : (n:ℝ) * (2^(u+g.p*g.k+g.p*t) + 2^(1+g.b+t+g.p*g.k) +
    2^(1+g.b+t+g.p*t)) < 2^(h+g.p*g.k+g.p*t) := by exact_mod_cast hb
  simp only [pow_add,pow_one,pow_mul] at hs
  rw [div_pow,div_pow,one_pow]
  field_simp
  linarith only [hs]

theorem improves_row (hit : improves g n t u h = true) (hn : 0 < n)
    {f : Fin n → ℂ → ℂ} (hf : ∀ i, LocalBound (f i) g)
    {ω z : ℂ} (hω : IsPrimitiveRoot ω g.k) (hz : ‖z‖ ≤ 2)
    (ha : ∀ i, ∑ j ∈ Finset.range t,
        ‖fourier ω g.k (fun k ↦ f i (ω^k)) j‖ * 2^j ≤ (2:ℝ)^u) :
    (∑ i, ‖f i z‖) ≤ (2:ℝ)^h := by
  have hn' : 0 < (n:ℝ) := by positivity
  apply le_of_mul_le_mul_left _ hn'
  rw [Finset.mul_sum]
  apply le_trans (Finset.sum_le_card_nsmul _ _ ((2:ℝ)^h)
    (fun i _ ↦ (improves_bound hit (hf i) hω hz (ha i)).le))
  simp

structure Phase where
  a : ℤ
  b : ℤ
  extra : ℕ
  top : ℕ

noncomputable def Phase.β (p : Phase) : ℂ :=
  ((p.a:ℂ) + p.b*Complex.I) / 100

def Phase.valid (p : Phase) (v : Return) : Bool := decide (
  p.a^2+p.b^2 < 810000 ∧ 90000000 * v.row.R ≤ 6931471803 * p.extra ∧
  v.T = p.top + p.extra)

theorem phase_bound {p : Phase} {v : Return} (hp : p.valid v = true)
    {f z c : ℂ} (hf : ‖f‖ ≤ (2:ℝ)^p.top) (hz : ‖z-c‖ ≤ (v.row.R:ℝ)/1000) :
    ‖f * Complex.exp (-p.β * (z-c))‖ ≤ (2:ℝ)^v.T := by
  obtain ⟨ha,hb,ht⟩ := of_decide_eq_true hp
  have hβ : ‖p.β‖ ≤ 9 := by
    rw [Phase.β,norm_div,Complex.norm_ofNat,div_le_iff₀ (by norm_num)]
    apply le_of_sq_le_sq _ (by norm_num)
    rw [Complex.sq_norm,Complex.normSq_apply]
    simp
    have hu : (p.a:ℝ)^2 + (p.b:ℝ)^2 < 810000 := by exact_mod_cast ha
    nlinarith
  have hr : (-p.β * (z-c)).re ≤ (p.extra:ℝ)*Real.log 2 := by
    apply (Complex.re_le_norm _).trans
    rw [norm_mul,norm_neg]
    apply (mul_le_mul hβ hz (norm_nonneg _) (by norm_num)).trans
    have he : 90000000 * (v.row.R:ℝ) ≤ 6931471803 * p.extra := by exact_mod_cast hb
    linarith only [he,mul_le_mul_of_nonneg_left Real.log_two_gt_d9.le (Nat.cast_nonneg p.extra)]
  rw [norm_mul,Complex.norm_exp,ht,pow_add]
  apply mul_le_mul hf _ (Real.exp_pos _).le (by positivity)
  have he := Real.exp_le_exp.mpr hr
  rwa [Real.exp_natCast_mul,Real.exp_log (by norm_num : (0:ℝ) < 2)] at he

structure Enclosure where
  base : ℕ
  bound : ℕ
  cert : Option (ℕ × ℕ)

def Enclosure.valid (n : ℕ) (g : Chart) (a : Enclosure) : Bool :=
  decide (g.p = 1 → g.b = a.base) &&
  match a.cert with
  | none => decide (a.bound = a.base)
  | some (t,u) => decide (a.bound < a.base) && improves g n t u a.bound

theorem product_power (a : List Enclosure) :
    (a.map (fun v ↦ (2:ℝ)^v.bound)).prod = (2:ℝ)^(a.map Enclosure.bound).sum := by
  induction a with
  | nil => simp
  | cons v a ih => simp [ih,pow_add]

def dimension (l : ℕ) := if l = 0 then 3 else 5
def overhead (l : ℕ) := if l = 0 then 2 else 3

theorem exceptional_combination (l raw : ℕ) (a : List Enclosure) {x : ℝ}
    (h0 : x ≤ (2:ℝ)^raw)
    (h1 : x ≤ (dimension l:ℝ) * (a.map (fun v ↦ (2:ℝ)^v.bound)).prod) :
    x ≤ (2:ℝ)^(min raw (overhead l + (a.map Enclosure.bound).sum)) := by
  rcases min_choice raw (overhead l + (a.map Enclosure.bound).sum) with hm|hm
  · rwa [hm]
  rw [hm,pow_add]
  apply h1.trans
  rw [product_power]
  apply mul_le_mul_of_nonneg_right _ (by positivity)
  by_cases h : l = 0 <;> norm_num [h,dimension,overhead]

structure ConeData where
  patch : ℕ
  scale : ℕ
  ppm : ℕ
  weights : List ℕ

def ConeData.valid (l : ℕ) (q : ConeData) : Bool :=
  decide (q.scale < 64 ∧ 0 < q.ppm ∧ q.ppm ≤ 900001) &&
  if l ≤ 1 then
    decide (q.weights.length = dimension l ∧ q.scale = 0) &&
      q.weights.all (fun w ↦ decide (0 < w ∧ w < 2^62))
  else q.weights.isEmpty

theorem ppm_contraction {l : ℕ} {a : ConeData} (h : a.valid l = true)
    {k : ℝ} (hk : k*1000000 ≤ a.ppm) : k < 1 := by
  simp only [ConeData.valid,Bool.and_eq_true,decide_eq_true_eq] at h
  have he : (a.ppm:ℝ) ≤ 900001 := by exact_mod_cast h.1.2.2
  linarith

end Coverage
