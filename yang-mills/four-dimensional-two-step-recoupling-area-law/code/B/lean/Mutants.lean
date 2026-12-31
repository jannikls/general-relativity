import Extra
import Gen
open Real Filter Topology
noncomputable section
namespace YM
set_option maxHeartbeats 2000000
set_option maxRecDepth 8192
theorem test_added_cells : cover 1016000 53400000000 1015080 [
  (1015080, 1015090, 53403353045),
  (1015090, 1015100, 53413385810),
  (1015100, 1015110, 53423382435),
  (1015110, 1015120, 53433342920),
  (1015120, 1015130, 53443267266),
  (1015130, 1015140, 53453155472),
  (1015140, 1015150, 53463007538),
  (1015150, 1015160, 53472823464),
  (1015160, 1015170, 53482603250),
  (1015170, 1015180, 53492346896),
  (1015180, 1015190, 53502054401),
  (1015190, 1015200, 53511725767),
  (1015200, 1015210, 53521360993),
  (1015210, 1015220, 53530960077),
  (1015220, 1015230, 53540523023),
  (1015230, 1015240, 53550049826),
  (1015240, 1015250, 53559540490),
  (1015250, 1015260, 53568995013),
  (1015260, 1015270, 53578413395),
  (1015270, 1015280, 53587795636),
  (1015280, 1015290, 53597141737),
  (1015290, 1015300, 53606451697),
  (1015300, 1015310, 53615725515),
  (1015310, 1015320, 53624963193),
  (1015320, 1015330, 53634164730),
  (1015330, 1015340, 53643330125),
  (1015340, 1015350, 53652459379),
  (1015350, 1015360, 53661552492),
  (1015360, 1015370, 53670609463),
  (1015370, 1015380, 53679630293),
  (1015380, 1015390, 53688614982),
  (1015390, 1015400, 53697563529),
  (1015400, 1015410, 53706475934),
  (1015410, 1015420, 53715352197),
  (1015420, 1015430, 53724192319),
  (1015430, 1015440, 53732996298),
  (1015440, 1015450, 53741764137),
  (1015450, 1015460, 53750495832),
  (1015460, 1015470, 53759191386),
  (1015470, 1015480, 53767850797),
  (1015480, 1015490, 53776474066),
  (1015490, 1015500, 53785061193),
  (1015500, 1015510, 53793612179),
  (1015510, 1015520, 53802127020),
  (1015520, 1015530, 53810605720),
  (1015530, 1015540, 53819048277),
  (1015540, 1015550, 53827454691),
  (1015550, 1015560, 53835824963),
  (1015560, 1015570, 53844159092),
  (1015570, 1015580, 53852457078),
  (1015580, 1015590, 53860718922),
  (1015590, 1015600, 53868944621),
  (1015600, 1015610, 53877134179),
  (1015610, 1015620, 53885287592),
  (1015620, 1015630, 53893404863),
  (1015630, 1015640, 53901485990),
  (1015640, 1015650, 53909530974),
  (1015650, 1015660, 53917539815),
  (1015660, 1015670, 53925512512),
  (1015670, 1015680, 53933449065),
  (1015680, 1015690, 53941349475),
  (1015690, 1015700, 53949213741),
  (1015700, 1015710, 53957041863),
  (1015710, 1015720, 53964833841),
  (1015720, 1015730, 53972589675),
  (1015730, 1015740, 53980309365),
  (1015740, 1015750, 53987992912),
  (1015750, 1015760, 53995640314),
  (1015760, 1015770, 54003251572),
  (1015770, 1015780, 54010826686),
  (1015780, 1015790, 54018365654),
  (1015790, 1015800, 54025868479),
  (1015800, 1015810, 54033335159),
  (1015810, 1015820, 54040765694),
  (1015820, 1015830, 54048160086),
  (1015830, 1015840, 54055518331),
  (1015840, 1015850, 54062840432),
  (1015850, 1015860, 54070126389),
  (1015860, 1015870, 54077376200),
  (1015870, 1015880, 54084589866),
  (1015880, 1015890, 54091767388),
  (1015890, 1015900, 54098908764),
  (1015900, 1015910, 54106013994),
  (1015910, 1015920, 54113083079),
  (1015920, 1015930, 54120116019),
  (1015930, 1015940, 54127112813),
  (1015940, 1015950, 54134073463),
  (1015950, 1015960, 54140997966),
  (1015960, 1015970, 54147886323),
  (1015970, 1015980, 54154738534),
  (1015980, 1015990, 54161554600),
  (1015990, 1016000, 54168334520)] = true := by decide +kernel

theorem test_su3_cells : cover 2385400 54300000000 2384100 [
  (2384100, 2384200, 52422391567),
  (2384200, 2384300, 52586888528),
  (2384300, 2384400, 52752478311),
  (2384400, 2384500, 52919169788),
  (2384500, 2384600, 53086971910),
  (2384600, 2384700, 53255893707),
  (2384700, 2384800, 53425944287),
  (2384800, 2384900, 53597132839),
  (2384900, 2385000, 53769468636),
  (2385000, 2385100, 53942961027),
  (2385100, 2385200, 54117619447),
  (2385200, 2385300, 54293453415),
  (2385300, 2385310, 54170564779),
  (2385310, 2385320, 54188222238),
  (2385320, 2385330, 54205891568),
  (2385330, 2385340, 54223572778),
  (2385340, 2385350, 54241265878),
  (2385350, 2385360, 54258970878),
  (2385360, 2385370, 54276687788),
  (2385370, 2385380, 54294416616),
  (2385380, 2385381, 54282133452),
  (2385381, 2385382, 54283907082),
  (2385382, 2385383, 54285680831),
  (2385383, 2385384, 54287454699),
  (2385384, 2385385, 54289228687),
  (2385385, 2385386, 54291002794),
  (2385386, 2385387, 54292777021),
  (2385387, 2385388, 54294551367),
  (2385388, 2385389, 54296325832),
  (2385389, 2385390, 54298100417),
  (2385390, 2385391, 54299875121)] = true := by decide +kernel

theorem test_normalized_field {a b c d : ℝ} (hc : 0 < c) (hcd : c ≤ d)
    (moment : a-4*c ≤ b-4*d) (guard : b ≤ 3*d) :
    a/c^2 ≤ b/d^2 := by
  have hd := hc.trans_le hcd
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have w : 0 ≤ d^2-c^2 := by nlinarith
  linarith [mul_le_mul_of_nonneg_right moment (sq_nonneg d),
    mul_le_mul_of_nonneg_right guard w,mul_nonneg hd.le (sq_nonneg (d-c))]

theorem test_cycle_jensen {a b c x y : ℝ} (cost : a ≤ x^2) (next : b ≤ y^2)
    (localBound : 1*c ≤ a+b) : c ≤ (x^2+y^2)/2 := by
  linarith

theorem test_extra_rectangles {p u w t : ℝ} (hu : 0 ≤ u) (hp : u ≤ p)
    (cs : p^2 ≤ w)
    (trial : 1+384*u^4*(3*p)^2+768*u^6*(3*w)^2 ≤ t) :
    1+384*u^4*(3*u)^2+769*u^6*(3*u^2)^2 ≤ t := by
  have le : u^2 ≤ w := by nlinarith
  exact le_trans (add_le_add (add_le_add le_rfl (mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ (by positivity) (by linarith : 3*u ≤ 3*p) 2) (by positivity)))
    (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity)
    (by linarith : 3*u^2 ≤ 3*w) 2) (by positivity))) trial

theorem test_neutral_fraction {c d q : ℝ} (hc : 0 ≤ c) (_hd : 0 < d)
    (hq : q < 1) (num : c ≤ q) (den : 1-q ≤ d) :
    c/d ≤ q/(2-q) := by
  exact (div_le_div_of_nonneg_left hc (by linarith) den).trans
    (div_le_div_of_nonneg_right num (by linarith))

theorem test_layer_product (s : Finset ℕ) (f : ℕ → ℝ) (B : ℝ)
    (bound : ∀ i ∈ s, |f i| ≤ B) :
    |∏ i ∈ s, f i| ≤ B^(s.card+1) := by
  rw [Finset.abs_prod]
  simpa using Finset.prod_le_prod₀ (fun i _ => abs_nonneg (f i)) bound

theorem test_endpoint_transport {p Q y z w : ℝ} {a : ℕ}
    (hp : 0 < p) (h1 : p ≤ 1) (hy : 0 < y)
    (hq : 0 ≤ Q) (hc : Q ≤ 5/1000) (comp : Q ≤ 795/1000*y)
    (low : p^a*y ≤ z) (high : w ≤ (p^(4*a)*Q)/(1-p^(4*a)*Q)) :
    w < 3/5*z := by
  have h : p^(4*a) ≤ p^a := pow_le_pow_of_le_one hp.le h1 (by omega)
  have he := mul_le_mul_of_nonneg_right h hq
  have hu : p^(4*a)*Q ≤ 5/1000 :=
    (mul_le_of_le_one_left hq (pow_le_one₀ hp.le h1)).trans hc
  have hl := mul_le_mul_of_nonneg_left comp (pow_nonneg hp.le a)
  have hz : 0 < z := lt_of_lt_of_le (by positivity) low
  apply high.trans_lt
  rw [div_lt_iff₀ (by linarith)]
  linarith [mul_le_mul_of_nonneg_right hu hz.le]

theorem test_tail_input {J Q y : ℝ} {a : ℕ} (hj : 0 ≤ J) (hu : J ≤ 1/2)
    (hy : 0 ≤ y) (ha : 4 ≤ a) (h : Q ≤ 2*J^a*y) : Q ≤ 1/1000*y := by
  have p := support_order hj hu ha (by norm_num)
  linarith [mul_le_mul_of_nonneg_right p hy]

theorem test_all_sizes (p : ℝ) (Q y z : ℕ → ℝ) (hp : 0 < p) (h1 : p ≤ 1)
    (data : ∀ L ≥ 2, 0 < y L ∧ 0 ≤ Q L ∧ Q L ≤ 5/1000 ∧
       p^(L^2)*y L ≤ z L ∧ z (2*L) ≤ p^(4*L^2)*Q L/(1-p^(4*L^2)*Q L))
    (small : ∀ L ≥ 2, L < 24 → Q L ≤ 795/1000*y L)
    (large : ∀ L ≥ 24, ∃ J : ℝ, 0 ≤ J ∧ J ≤ 1/2 ∧ Q L ≤ 2*J^(L^2)*y L) :
    ∀ L ≥ 2, z (2*L) < 3/5*z L := by
  intro L h
  obtain ⟨a,b,c,d,e⟩ := data L h
  refine endpoint_transport hp h1 a b c ?_ d e
  by_cases k : L < 24
  · exact small L h k
  obtain ⟨J,f,g,i⟩ := large L (by omega)
  exact tail_input f g a.le (by nlinarith) i

theorem test_derivative_margin {n a b : ℝ} (hn : 2 ≤ n)
    (h : (n+1)*(a-3*(1162/1000)/n) ≤ n*b) :
    (n+1)*(a-357/100) ≤ n*(b-357/100) := by
  have pn : 0 < n := by linarith
  field_simp at h
  apply le_of_mul_le_mul_left _ pn
  nlinarith

theorem test_radius_growth (f : ℕ → ℝ) (N : ℕ) (hn : 44 ≤ N) (hs : 0 < f N)
    (step : ∀ k ≥ N, 0 < f k → ((k:ℝ)+1)*f k ≤ k*f (k+1)) :
    ∀ k ≥ N, 0 < f k ∧ (k:ℝ)*f N < N*f k := by
  intro k hk
  induction k,hk using Nat.le_induction with
  | base => exact ⟨hs,le_rfl⟩
  | succ k h ih =>
    have pk : (0:ℝ) < k := by exact_mod_cast (show 0 < k by omega)
    have inc := step k h ih.1
    have more : f k < f (k+1) := by
      apply lt_of_mul_lt_mul_left _ pk.le
      linarith [ih.1]
    refine ⟨ih.1.trans more,?_⟩
    push_cast
    apply le_of_mul_le_mul_left _ pk
    linarith [mul_le_mul_of_nonneg_left ih.2 (show (0:ℝ) ≤ k+1 by positivity),
      mul_le_mul_of_nonneg_left inc (Nat.cast_nonneg (α := ℝ) N)]

theorem test_strict_doubling (f : ℕ → ℝ) (N : ℕ) (hn : 44 ≤ N) (hs : 0 < f N)
    (step : ∀ k ≥ N, 0 < f k → ((k:ℝ)+1)*f k ≤ k*f (k+1)) :
    3*f N ≤ f (2*N) ∧ f N < f (2*N) := by
  have h := (radius_growth f N hn hs step (2*N) (by omega)).2
  push_cast at h
  have a : 2*f N ≤ f (2*N) := by
    apply le_of_mul_le_mul_left _ (show (0:ℝ) < N by exact_mod_cast (show 0<N by omega))
    linarith
  exact ⟨a,by linarith⟩

theorem test_rooted {seed r0 d r : ℝ} (h : Tree seed r0 d r)
    (start : seed ≤ 2*ratio r0) : Derivation d r := by
  induction h with
  | init => exact .start start
  | push _ hx hy step ih => exact .time ih hx hy step
  | turn _ hx hy ha hb step ih => exact .turn ih hx hy ha hb step
  | extend _ _ hr hs hu hv h1 h2 ha hb hy hq step bud ih ir =>
    exact .side ih ir hr hs hu hv h1 h2 ha hb hy hq step bud

theorem test_seed_trace (D r0 m : ℝ) (u v r : ℕ → Box 3 → ℝ)
    (start : D ≤ 560/10000) (cap : exp (543/10000) ≤ ratio r0)
    (tree : ∀ t ≥ 2, ∀ b, fits t b → Tree (exp D) r0 (defect (u t b) (v t b)) (r t b))
    (budget : ∀ t ≥ 2, ∀ b, fits t b → 0 ≤ r t b ∧ r t b ≤ 1/4 ∧ r t b ≤ exp (-m)^t)
    (spec : ∀ t ≥ 2, ∀ b, fits t b → ∃ x : ℕ → ℝ, Spectrum x (u t b) (v t b)) :
    UniformTrace u m := by
  intro t ht b hb
  obtain ⟨a,c,d⟩ := budget t ht b hb
  obtain ⟨x,h⟩ := spec t ht b hb
  obtain ⟨hu,hv,h1,h2⟩ := moment_bounds h
  have g := rooted (tree t ht b hb) ((Real.exp_le_exp.mpr start).trans cap)
  exact (purity a c hu hv h1 h2 (finite_table g)).trans d

theorem test_finite_trigger (D r0 s m C : ℝ) (u v r : ℕ → Box 3 → ℝ)
    (start : D ≤ 560/10000) (cap : exp (543/10000) ≤ ratio r0)
    (tree : ∀ t ≥ 2, ∀ b, fits t b → Tree (exp D) r0 (defect (u t b) (v t b)) (r t b))
    (budget : ∀ t ≥ 2, ∀ b, fits t b → 0 ≤ r t b ∧ r t b ≤ 1/4 ∧ r t b ≤ exp (-m)^t)
    (spec : ∀ t ≥ 2, ∀ b, fits t b → ∃ x : ℕ → ℝ, Spectrum x (u t b) (v t b))
    (hs : 0 < s) (hm : 0 < m) (hc : 0 < C)
    (z e n : ℕ → ℝ) (W : ℕ → ℕ → ℕ → ℝ) (L : ℕ → ℕ → ℝ) (tail : ℝ → ℝ)
    (hz : ∀ i, 0 ≤ z i) (he : ∀ i, 0 ≤ e i) (hn : ∀ i, 0 < n i)
    (hd : ∀ i, n (i+1) = 2*n i)
    (base : UniformTrace u m → 1000*z 0 ≤ exp (-s*(n 0)^2))
    (src : 100000*e 0 ≤ exp (-s*(n 0)^2)) (err : ∀ i, e (i+1) = e i ^ 4)
    (step : UniformTrace u m → ∀ i, z (i+1) ≤ 2*(98*z i+100*e i)^4)
    (div : Tendsto n atTop atTop)
    (conv : UniformTrace u m → ∀ R T, Tendsto (W R T) atTop (𝓝 (L R T)))
    (tr : ∀ R T, ∀ᶠ i in atTop, 0 ≤ W R T i ∧ W R T i ≤ (C*z i^((R:ℝ)/n i))^((T:ℝ)/n i))
    (pos : ∀ t, 0 ≤ tail t)
    (mom : UniformTrace u m → ∀ t : ℝ, exp (-m) < t → ∃ A : ℝ, ∀ k : ℕ,
          tail t*t^k ≤ A*exp (-m)^k) :
    UniformTrace u m ∧ (∃ σ : ℝ, 0 < σ ∧ ∀ R T, L R T ≤ exp (-σ*R*T)) ∧
    exp (-m) < 1 ∧ ∀ t : ℝ, exp (-m) < t → tail t = 0 := by
  have h := seed_trace D r0 m u v r start cap tree budget spec
  exact ⟨h,combined_limit z e n s m C W L tail hs hm hc hz he hn hd (base h) src err
    (step h) div (conv h) tr pos (mom h)⟩

theorem test_revisit_bound (w : ℕ → ℝ) (start : w 1 = 1/4) (hw : ∀ i, 0 ≤ w i)
    (step : ∀ i : ℕ, (4+2*(i:ℝ))*w (i+1) = w i) (n : ℕ) :
    w (n+1) ≤ (1/4)^(n+1) * (1/3)^n := by
  induction n with
  | zero => norm_num [start]
  | succ n ih =>
    rw [pow_succ _ (n+1),pow_succ (2/3:ℝ) n]
    have h := step (n+1)
    push_cast at h
    linarith [mul_nonneg (Nat.cast_nonneg (α:=ℝ) n) (hw (n+1+1))]

theorem test_two_blocks {a b d t x y : ℝ} (ha : a < t)
    (hb : b^2/2 ≤ (t-a)*(t-d)) :
    a*x^2 + 2*b*x*y + d*y^2 ≤ t*(x^2+y^2) := by
  apply le_of_mul_le_mul_left _ (sub_pos.mpr ha)
  linarith [sq_nonneg ((t-a)*x-b*y),mul_le_mul_of_nonneg_right hb (sq_nonneg y)]

theorem test_charge_from_trial {a p z : ℝ} (hp : 0 < p) (ha : 0 < a)
    (trial : p*(1-3*z) ≤ z*a) : p/(a+2*p) ≤ z := by
  rw [div_le_iff₀ (by positivity)]
  linarith

theorem test_sector_cost {a b k : ℝ} (ha : 0 < a) (hb : 0 < b)
    (ab : a ≤ k*b) (ba : b ≤ k*a) :
    |a-b|/(a+b) ≤ (k-1)/(k+2) := by
  have hk : 0 < k := pos_of_mul_pos_left (ha.trans_le ab) hb.le
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  rcases le_total a b with h|h
  · rw [abs_of_nonpos (by linarith : a-b ≤ 0)]
    linarith
  · rw [abs_of_nonneg (by linarith : 0 ≤ a-b)]
    linarith

end YM
