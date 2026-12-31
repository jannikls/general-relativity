import Finite
open Real Finset KerrLift
namespace Assembly
/-- certified rows (lower end, upper end, row floor, total finite-spin charge), units 1e-3 and 1e-10 -/
def directRows : List (ℕ × ℕ × ℕ × ℕ) := [(0,20,113970000,700000),(20,40,118720000,700000),(40,60,121830000,700000),(60,80,126700000,700000),(80,100,133130000,700000),(100,120,141230000,700000),(120,140,150850000,700000),(140,160,161700000,700000),(160,180,174000000,700000),(180,200,187100000,700000),(200,250,195160000,700000),(250,300,235120000,700000),(300,350,278310000,700000),(350,400,320350000,700000),(400,450,361160000,700000),(450,500,396360000,700000),(500,550,426310000,700000),(550,600,448840000,700000),(600,650,464930000,700000),(650,700,472150000,700000),(700,750,473820000,700000),(750,800,467960000,700000),(800,850,456820000,700000),(850,900,441570000,700000),(900,950,421880000,700000),(950,1000,400700000,700000),(1000,1100,343760000,700000),(1100,1200,299820000,700000),(1200,1300,259980000,700000),(1300,1400,219110000,700000),(1400,1500,185780000,700000),(1500,1600,156440000,700000),(1600,1700,131470000,700000),(1700,1800,110980000,700000),(1800,1900,93540000,700000),(1900,2000,79090000,700000),(2000,2100,67440000,700000),(2100,2200,57380000,700000),(2200,2300,48400000,700000),(2300,2400,41620000,700000),(2400,2500,35620000,700000),(2500,2600,30590000,700000),(2600,2700,26230000,700000),(2700,2800,22710000,700000),(2800,2900,19700000,700000),(2900,3000,16970000,700000),(3000,3100,14700000,700000),(3100,3200,12670000,700000),(3200,3300,10960000,700000),(3300,3400,9590000,700000),(3400,3500,8260000,700000),(3500,3600,7090000,700000)
]
def farRows : List (ℕ × ℕ × ℕ × ℕ) := [(0,10,495360000,20000000),(10,20,485970000,20000000),(20,30,470270000,20000000),(30,40,456470000,20000000),(40,50,434470000,20000000),(50,60,422280000,20000000),(60,70,404090000,20000000),(70,80,389050000,20000000),(80,90,368010000,20000000),(90,100,351640000,20000000)
]
def midRows : List (ℕ × ℕ × ℕ × ℕ) := [(100,120,113860000,12500000),(120,140,126500000,12500000),(140,160,123570000,12500000),(160,180,117800000,12500000),(180,200,124000000,12500000),(200,220,108410000,12500000),(220,240,99270000,12500000),(240,260,106020000,12500000),(260,280,104900000,12500000),(280,300,106150000,12500000),(300,320,118330000,12500000),(320,340,135770000,12500000),(340,360,156070000,12500000),(360,380,182460000,12500000),(380,400,205210000,12500000),(400,420,236710000,12500000),(420,440,270240000,12500000),(440,460,301430000,12500000),(460,480,336120000,12500000),(480,500,367420000,12500000),(500,520,400570000,12500000),(520,530,545360000,12500000)
]
def tiles (lo hi : ℕ) : List (ℕ × ℕ × ℕ × ℕ) → Bool
  | [] => lo == hi
  | (x,y,_,_) :: l => x == lo && decide (x < y) && tiles y hi l
theorem direct_tiled : tiles 0 3600 directRows = true := by decide +kernel                          -- 30
theorem translated_tiled : tiles 0 530 (farRows ++ midRows) = true := by decide +kernel              -- 31
theorem row_number : directRows.length + farRows.length + midRows.length = 84 := by decide +kernel   -- 32
-- 33 a tiled list has a row over every integer cell
theorem tiles_sound (hi : ℕ) : ∀ (l : List (ℕ × ℕ × ℕ × ℕ)) (lo n : ℕ), tiles lo hi l = true → lo ≤ n → n < hi →
    ∃ r ∈ l, r.1 ≤ n ∧ n < r.2.1 := by
  intro l; induction l with
  | nil => intro lo n h h1 h2; simp [tiles] at h; omega
  | cons r l ih =>
    obtain ⟨x, y, f, c⟩ := r
    intro lo n h h1 h2
    simp only [tiles, Bool.and_eq_true, beq_iff_eq, decide_eq_true_eq] at h
    obtain ⟨⟨hx, hxy⟩, ht⟩ := h
    by_cases hn : n < y
    · exact ⟨(x,y,f,c), by simp, by simp; omega, by simpa using hn⟩
    · obtain ⟨r, hr, h3⟩ := ih y n ht (by omega) h2
      exact ⟨r, by simp [hr], h3⟩
-- 34 direct rows: net floor clears 0.0039 after the factor (1+ξ²)^{3/2}; squared, integer form
theorem direct_weighted : directRows.all (fun r => decide (r.2.2.2 < r.2.2.1) &&
    decide (39000000^2*10^18 ≤ (r.2.2.1-r.2.2.2)^2*(10^6+r.1^2)^3)) = true := by decide +kernel
-- 35 translated rows: net floor at least 86000000/1e10
theorem translated_net : (farRows ++ midRows).all (fun r => decide (r.2.2.2 + 86000000 ≤ r.2.2.1)) = true := by decide +kernel
-- 36 outer floor minus low-frequency charge
theorem outer_net : (39:ℝ)/10000 ≤ 56/10^4 - 3/10^6 := by norm_num
-- 37 passage from a^6 C to a^3 R^3 C on one row, rho = R/a
theorem weight_gain (f F rho lo : ℝ) (hf : 0 < f) (hF : f ≤ F) (hr : 0 < rho) (hl : 1 + lo^2 ≤ rho^2)
    (h : (39/10000)^2 ≤ f^2*(1+lo^2)^3) : 39/10000 ≤ F*rho^3 := by
  have h1 : (1+lo^2)^3 ≤ (rho^2)^3 := pow_le_pow_left₀ (by positivity) hl 3
  have h2 : (39/10000)^2 ≤ (f*rho^3)^2 := by
    have := mul_le_mul_of_nonneg_left h1 (sq_nonneg f); nlinarith
  have h3 : 39/10000 ≤ f*rho^3 := by
    by_contra hc
    have := pow_lt_pow_left₀ (not_le.mp hc) (by positivity) (two_ne_zero)
    linarith
  exact h3.trans (mul_le_mul_of_nonneg_right hF (by positivity))
-- 38 the row variable of the translated charts
theorem gamma_exists (z : ℝ) (h1 : 36/10 ≤ z) : ∃ g : ℝ, 0 < g ∧ z*g^2 = 1 ∧ 1000*g < 530 := by
  refine ⟨1/√z, by positivity, ?_, ?_⟩
  · rw [div_pow, sq_sqrt (by linarith)]; field_simp
  · have h2 : (1000/530:ℝ) < √z := by
      apply lt_sqrt_of_sq_lt; norm_num; linarith
    have h3 : 0 < √z := by linarith
    rw [mul_one_div, div_lt_iff₀ h3]; linarith
-- 39 assembly: 84 rows, 4 charts, all spins up to a0
theorem finite_cap_lift (C : ℝ → ℝ → ℝ)
    (hD : ∀ r ∈ directRows, ∀ a z, 0 < a → a ≤ a0 → (r.1:ℝ)/1000 ≤ z → z ≤ (r.2.1:ℝ)/1000 →
      (r.2.2.1:ℝ)/10^10 - (r.2.2.2:ℝ)/10^10 ≤ a^6*C a (z*a))
    (hT : ∀ r ∈ farRows ++ midRows, ∀ a z g, 0 < a → a ≤ a0 → 0 < g → z*g^2 = 1 → z ≤ 10^6 →
      (r.1:ℝ)/1000 ≤ g → g ≤ (r.2.1:ℝ)/1000 →
      (r.2.2.1:ℝ)/10^10 - (r.2.2.2:ℝ)/10^10 ≤ z^3*(a^6*C a (z*a)))
    (hO : ∀ a z rho, 0 < a → a ≤ a0 → 10^6 ≤ z → z*a ≤ 1 → 0 < rho → rho^2 = 1+z^2 →
      56/10^4 - 3/10^6 ≤ a^6*C a (z*a)*rho^3) :
    ∀ a z rho, 0 < a → a ≤ a0 → 0 ≤ z → z*a ≤ 1 → 0 < rho → rho^2 = 1+z^2 → 39/10000 ≤ a^6*C a (z*a)*rho^3 := by
  intro a z rho h0 h1 hz hx hr hrho
  rcases lt_or_ge z (36/10) with h | h
  · have hfl : ⌊1000*z⌋₊ < 3600 := by rw [Nat.floor_lt (by positivity)]; push_cast; linarith
    obtain ⟨r, hm, lowerEdge, r2⟩ := tiles_sound 3600 directRows 0 _ direct_tiled (Nat.zero_le _) hfl
    have e1 : (r.1:ℝ) ≤ 1000*z := (Nat.cast_le.mpr lowerEdge).trans (Nat.floor_le (by positivity))
    have e2 : 1000*z < r.2.1 := (Nat.floor_lt (by positivity)).mp r2
    have hb := hD r hm a z h0 h1 (by linarith) (by linarith)
    have hw := List.all_eq_true.mp direct_weighted r hm
    simp only [Bool.and_eq_true, decide_eq_true_eq] at hw
    obtain ⟨w1, w2⟩ := hw
    have w3 : ((r.2.2.1-r.2.2.2 : ℕ):ℝ) = (r.2.2.1:ℝ) - r.2.2.2 := by rw [Nat.cast_sub w1.le]
    have w4 : (39000000:ℝ)^2*10^18 ≤ ((r.2.2.1:ℝ)-r.2.2.2)^2*(10^6+(r.1:ℝ)^2)^3 := by rw [← w3]; exact_mod_cast w2
    have w5 : (r.2.2.2:ℝ) < r.2.2.1 := by exact_mod_cast w1
    refine weight_gain _ _ rho ((r.1:ℝ)/1000) (by linarith) hb hr ?_ ?_
    · rw [hrho]
      have : ((r.1:ℝ)/1000)^2 ≤ z^2 := pow_le_pow_left₀ (by positivity) (by linarith) 2
      linarith
    · have : ((r.2.2.1:ℝ)/10^10 - r.2.2.2/10^10)^2*(1+((r.1:ℝ)/1000)^2)^3
          = ((r.2.2.1:ℝ)-r.2.2.2)^2*(10^6+(r.1:ℝ)^2)^3/10^38 := by ring
      rw [this, le_div_iff₀ (by positivity)]; linarith
  rcases le_total z (10^6) with h2 | h2
  · obtain ⟨g, g0, g1, g2⟩ := gamma_exists z h
    have hfl : ⌊1000*g⌋₊ < 530 := by rw [Nat.floor_lt (by positivity)]; exact_mod_cast g2
    obtain ⟨r, hm, lowerEdge, r2⟩ := tiles_sound 530 _ 0 _ translated_tiled (Nat.zero_le _) hfl
    have e1 : (r.1:ℝ) ≤ 1000*g := (Nat.cast_le.mpr lowerEdge).trans (Nat.floor_le (by positivity))
    have e2 : 1000*g < r.2.1 := (Nat.floor_lt (by positivity)).mp r2
    have hb := hT r hm a z g h0 h1 g0 g1 h2 (by linarith) (by linarith)
    have hw := List.all_eq_true.mp translated_net r hm
    simp only [decide_eq_true_eq] at hw
    have w1 : (r.2.2.2:ℝ) + 86000000 ≤ r.2.2.1 := by exact_mod_cast hw
    have hb2 : 39/10000 ≤ z^3*(a^6*C a (z*a)) := by linarith
    have hz3 : 0 < z^3 := by positivity
    have hpos : 0 < a^6*C a (z*a) := by
      by_contra hc
      have := mul_nonpos_of_nonneg_of_nonpos hz3.le (not_lt.mp hc); linarith
    have hzr : z ≤ rho := by nlinarith
    have hzr3 : z^3 ≤ rho^3 := pow_le_pow_left₀ hz hzr 3
    nlinarith [mul_le_mul_of_nonneg_left hzr3 hpos.le]
  · exact outer_net.trans (hO a z rho h0 h1 h2 hx hr hrho)
-- 40 positivity of the coefficient itself
theorem coefficient_positive (a R C n : ℝ) (ha : 0 < a) (hR : 0 < R) (hn : 0 < n) (h : n ≤ a^3*R^3*C) : 0 < C := by
  by_contra hc
  have : a^3*R^3*C ≤ 0 := mul_nonpos_of_nonneg_of_nonpos (by positivity) (not_lt.mp hc)
  linarith

structure Regions (C : ℝ → ℝ → ℝ) : Prop where
  direct : ∀ r ∈ directRows, ∀ a z, 0 < a → a ≤ a0 → (r.1:ℝ)/1000 ≤ z → z ≤ (r.2.1:ℝ)/1000 →
    (r.2.2.1:ℝ)/10^10 - (r.2.2.2:ℝ)/10^10 ≤ a^6*C a (z*a)
  translated : ∀ r ∈ farRows ++ midRows, ∀ a z g, 0 < a → a ≤ a0 → 0 < g → z*g^2 = 1 → z ≤ 10^6 →
    (r.1:ℝ)/1000 ≤ g → g ≤ (r.2.1:ℝ)/1000 →
    (r.2.2.1:ℝ)/10^10 - (r.2.2.2:ℝ)/10^10 ≤ z^3*(a^6*C a (z*a))
  exterior : ∀ a z rho, 0 < a → a ≤ a0 → 10^6 ≤ z → z*a ≤ 1 → 0 < rho → rho^2 = 1+z^2 →
    56/10^4 - 3/10^6 ≤ a^6*C a (z*a)*rho^3

theorem all_latitudes (C : ℝ → ℝ → ℝ) (H : Regions C)
    (a θ : ℝ) (ha : 0 < a) (hc : a ≤ 1/10^8) :
    0.0039 ≤ a^3*(√(a^2+cos θ^2))^3*C a |cos θ| ∧ 0 < C a |cos θ| := by
  let x := |cos θ|
  have hx : x ≤ 1 := Real.abs_cos_le_one θ
  have hx0 : 0 ≤ x := abs_nonneg _
  have hx1 : x/a*a=x := div_mul_cancel₀ _ ha.ne'
  have hr : 0 < √(a^2+x^2) := by positivity
  have hh := finite_cap_lift C H.direct H.translated H.exterior
    a (x/a) (√(a^2+x^2)/a) ha hc (by positivity) (by rwa [hx1]) (by positivity) (Finite.ratio_sq a x ha)
  rw [hx1, Window.scaled_identity (C a x) a _ _ (by rw [mul_div_cancel₀ _ ha.ne'] : √(a^2+x^2) = a*(√(a^2+x^2)/a))] at hh
  have hc' := coefficient_positive a _ _ _ ha hr (by norm_num) hh
  constructor
  · change 0.0039 ≤ a^3*(√(a^2+cos θ^2))^3*C a x
    have he : x^2 = cos θ^2 := sq_abs _
    rw [← he]
    linarith
  · exact hc'
end Assembly
