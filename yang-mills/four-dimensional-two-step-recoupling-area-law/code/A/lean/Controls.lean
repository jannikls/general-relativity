import Extra
import Gen
import Recouple
open Real Filter Topology
noncomputable section
namespace YM
set_option maxHeartbeats 2000000
set_option maxRecDepth 8192
theorem test_added_cells : cover 1021000 54300000000 1016000 [
  (1016000, 1016050, 47420218568),
  (1016050, 1016100, 47470580837),
  (1016100, 1016150, 47520041302),
  (1016150, 1016200, 47568599960),
  (1016200, 1016250, 47616256808),
  (1016250, 1016300, 47663011848),
  (1016300, 1016350, 47708865076),
  (1016350, 1016400, 47753816489),
  (1016400, 1016450, 47797866087),
  (1016450, 1016500, 47841013868),
  (1016500, 1016550, 47883259831),
  (1016550, 1016600, 47924603971),
  (1016600, 1016650, 47965046291),
  (1016650, 1016700, 48004586785),
  (1016700, 1016750, 48043225452),
  (1016750, 1016800, 48080962292),
  (1016800, 1016850, 48117797301),
  (1016850, 1016900, 48153730479),
  (1016900, 1016950, 48188761822),
  (1016950, 1017000, 48222891330),
  (1017000, 1017050, 48256119000),
  (1017050, 1017100, 48288444830),
  (1017100, 1017150, 48319868819),
  (1017150, 1017200, 48350390964),
  (1017200, 1017250, 48380011263),
  (1017250, 1017300, 48408729715),
  (1017300, 1017350, 48436546317),
  (1017350, 1017400, 48463461067),
  (1017400, 1017450, 48489473964),
  (1017450, 1017500, 48514585005),
  (1017500, 1017550, 48538794189),
  (1017550, 1017600, 48562101512),
  (1017600, 1017650, 48584506973),
  (1017650, 1017700, 48606010570),
  (1017700, 1017750, 48626612302),
  (1017750, 1017800, 48646312164),
  (1017800, 1017850, 48665110156),
  (1017850, 1017900, 48683006277),
  (1017900, 1017950, 48700000522),
  (1017950, 1018000, 48716092889),
  (1018000, 1018050, 48768839894),
  (1018050, 1018100, 48820685017),
  (1018100, 1018150, 48871628255),
  (1018150, 1018200, 48921669608),
  (1018200, 1018250, 48970809074),
  (1018250, 1018300, 49019046648),
  (1018300, 1018350, 49066382331),
  (1018350, 1018400, 49112816118),
  (1018400, 1018450, 49158348008),
  (1018450, 1018500, 49202977997),
  (1018500, 1018550, 49246706086),
  (1018550, 1018600, 49289532270),
  (1018600, 1018650, 49331456548),
  (1018650, 1018700, 49372478916),
  (1018700, 1018750, 49412599373),
  (1018750, 1018800, 49451817916),
  (1018800, 1018850, 49490134543),
  (1018850, 1018900, 49527549251),
  (1018900, 1018950, 49564062037),
  (1018950, 1019000, 49599672901),
  (1019000, 1019050, 49634381838),
  (1019050, 1019100, 49668188847),
  (1019100, 1019150, 49701093923),
  (1019150, 1019200, 49733097067),
  (1019200, 1019250, 49764198275),
  (1019250, 1019300, 49794397543),
  (1019300, 1019350, 49823694870),
  (1019350, 1019400, 49852090253),
  (1019400, 1019450, 49879583690),
  (1019450, 1019500, 49906175177),
  (1019500, 1019550, 49931864712),
  (1019550, 1019600, 49956652293),
  (1019600, 1019650, 49980537916),
  (1019650, 1019700, 50003521580),
  (1019700, 1019750, 50025603281),
  (1019750, 1019800, 50046783017),
  (1019800, 1019850, 50067060784),
  (1019850, 1019900, 50086436581),
  (1019900, 1019950, 50104910403),
  (1019950, 1020000, 50122482251),
  (1020000, 1020050, 50195640918),
  (1020050, 1020100, 50267897603),
  (1020100, 1020150, 50339252303),
  (1020150, 1020200, 50409705015),
  (1020200, 1020250, 50479255738),
  (1020250, 1020300, 50547904466),
  (1020300, 1020350, 50615651198),
  (1020350, 1020400, 50682495931),
  (1020400, 1020450, 50748438661),
  (1020450, 1020500, 50813479387),
  (1020500, 1020550, 50877618104),
  (1020550, 1020600, 50940854809),
  (1020600, 1020650, 51003189500),
  (1020650, 1020700, 51064622174),
  (1020700, 1020750, 51125152829),
  (1020750, 1020800, 51184781459),
  (1020800, 1020850, 51243508063),
  (1020850, 1020900, 51301332637),
  (1020900, 1020950, 51358255179),
  (1020950, 1021000, 51414275686)] = true := by decide +kernel

theorem test_su3_cells : cover 2409227 54300000000 2385391 [
  (2385391, 2385891, 34292588739),
  (2385891, 2386391, 34491871184),
  (2386391, 2386891, 34695137192),
  (2386891, 2387391, 34902533853),
  (2387391, 2387891, 35114214642),
  (2387891, 2388391, 35330339731),
  (2388391, 2388891, 35551076323),
  (2388891, 2389391, 35776599002),
  (2389391, 2389891, 36007090101),
  (2389891, 2390391, 36242740089),
  (2390391, 2390891, 36483747991),
  (2390891, 2391391, 36730321815),
  (2391391, 2391891, 36982679019),
  (2391891, 2392391, 37241046997),
  (2392391, 2392891, 37505663593),
  (2392891, 2393391, 37772154020),
  (2393391, 2393891, 38044644471),
  (2393891, 2394391, 38323903179),
  (2394391, 2394891, 38609992231),
  (2394891, 2395391, 38901975004),
  (2395391, 2395891, 39201459104),
  (2395891, 2396391, 39508750702),
  (2396391, 2396891, 39822451269),
  (2396891, 2397391, 40142380255),
  (2397391, 2397891, 40470531609),
  (2397891, 2398391, 40806661916),
  (2398391, 2398891, 41151864268),
  (2398891, 2399391, 41506555224),
  (2399391, 2399891, 41870537351),
  (2399891, 2400000, 41325456696),
  (2400000, 2400500, 43241334943),
  (2400500, 2401000, 43730862207),
  (2401000, 2401500, 44237758189),
  (2401500, 2402000, 44762908555),
  (2402000, 2402500, 45307252413),
  (2402500, 2403000, 45871786082),
  (2403000, 2403500, 46457567171),
  (2403500, 2404000, 47065718991),
  (2404000, 2404500, 47697435342),
  (2404500, 2405000, 48353985694),
  (2405000, 2405500, 49036720818),
  (2405500, 2406000, 49747078900),
  (2406000, 2406500, 50486592183),
  (2406500, 2407000, 51256894199),
  (2407000, 2407500, 52059727639),
  (2407500, 2408000, 52896952934),
  (2408000, 2408500, 53770557611),
  (2408500, 2408600, 53299988911),
  (2408600, 2408700, 53480710857),
  (2408700, 2408800, 53663008365),
  (2408800, 2408900, 53846899614),
  (2408900, 2409000, 54032403031),
  (2409000, 2409100, 54219537295),
  (2409100, 2409110, 54091955004),
  (2409110, 2409120, 54110773004),
  (2409120, 2409130, 54129607540),
  (2409130, 2409140, 54148458632),
  (2409140, 2409150, 54167326298),
  (2409150, 2409160, 54186210559),
  (2409160, 2409170, 54205111432),
  (2409170, 2409180, 54224028938),
  (2409180, 2409190, 54242963095),
  (2409190, 2409200, 54261913923),
  (2409200, 2409210, 54280881441),
  (2409210, 2409220, 54299865669),
  (2409220, 2409221, 54287122748),
  (2409221, 2409222, 54289022234),
  (2409222, 2409223, 54290921887),
  (2409223, 2409224, 54292821708),
  (2409224, 2409225, 54294721697),
  (2409225, 2409226, 54296621852),
  (2409226, 2409227, 54298522175)] = true := by decide +kernel

theorem test_shared_channel {l h r c L H R : ℝ} (hl : 0 ≤ l) (hr : 0 ≤ r)
    (lo : l ≤ L) (hi : h ≤ H) (near : r ≤ R) (cc : c^2 ≤ l*r) :
    l+h+2*c ≤ L+H+2*Real.sqrt (L*R) := by
  have t := mul_le_mul lo near hr (hl.trans lo)
  have hc : c ≤ Real.sqrt (L*R) :=
    (le_abs_self c).trans (by rw [← Real.sqrt_sq_eq_abs]; exact Real.sqrt_le_sqrt (cc.trans t))
  linarith

theorem test_parseval_block {ι : Type} (s : Finset ι) (x : ι → ℝ) (M E : ℝ)
    (hi : ∀ i ∈ s, |x i| ≤ M) (moment : ∑ i ∈ s, x i ^ 2 ≤ E) :
    ∑ i ∈ s, x i ^ 4 ≤ M^2*E := by
  refine le_trans ?_ (mul_le_mul_of_nonneg_left moment (sq_nonneg M))
  rw [Finset.mul_sum]
  apply Finset.sum_le_sum
  intro i h
  have a := pow_le_pow_left₀ (abs_nonneg _) (hi i h) 2
  rw [sq_abs] at a
  nlinarith [mul_le_mul_of_nonneg_right a (sq_nonneg (x i))]

theorem test_two_doublings {a b d m : ℝ} (ha : 0 ≤ a) (hb : 0 ≤ b)
    (hd : 0 ≤ d) (ua : a ≤ m^2) (ub : b ≤ m^2) (hm : 0 ≤ m)
    (first : a ≤ b+2*m*d) : a^2 ≤ b^2 + 4*m^3*d := by
  have t := square_increment ha hb (show 0 ≤ 2*m*d by positivity) ua ub first
  linarith

theorem test_adjoint_minor {a b z p h : ℝ} (hz : 1 ≤ z) (_hp : 0 ≤ p)
    (_hh : 0 ≤ h) (d : (1+h)*z ≤ a) (e : |b| ≤ p*z)
    (guard : p^2 ≤ 1+h) : (1+h-p^2)^2 ≤ (z*a-b^2)^2 := by
  have hz0 : 0 ≤ z := by linarith
  have t := pow_le_pow_left₀ (abs_nonneg _) e 2
  rw [sq_abs] at t
  have g : 0 ≤ 1+h-p^2 := by linarith
  apply pow_le_pow_left₀ g
  linarith [mul_le_mul_of_nonneg_left d hz0, mul_nonneg g (show 0 ≤ z^2-1 by nlinarith)]

theorem test_page_third (x y z : ℝ) :
    (1+3*x+3*y+z)-3*(1+2*x+y)*(1+x)+2*(1+x)^3 = z-3*x*y+2*x^3 := by ring

theorem test_page_variance {x y : ℝ} (moment : x^2 ≤ y) :
    (1+2*x+y) - (1+x)^2 = y-x^2 ∧ 0 ≤ y-x^2 := by
  exact ⟨by ring,sub_nonneg.mpr moment⟩

theorem test_fourth_budget {N a b c d E H : ℝ} (hn : 0 ≤ N)
    (h1 : a ≤ E) (h2 : b ≤ E^2) (h3 : c ≤ E*H^2) (h4 : d ≤ H^4) :
    N^4+4*N^3*a+6*N^2*b+4*N*c+d ≤
    N^4+4*N^3*E+6*(N*E)^2+4*N*E*H^2+H^4 := by
  linarith [mul_le_mul_of_nonneg_left h1 (show 0 ≤ N^3 by positivity),
    mul_le_mul_of_nonneg_left h2 (sq_nonneg N), mul_le_mul_of_nonneg_left h3 hn]

theorem test_cubic_budget {c b d E H : ℝ} (he : 0 ≤ E) (hd : 0 ≤ d)
    (hcs : c^2 ≤ b*d) (h2 : b ≤ E^2) (h4 : d ≤ H^4) :
    c ≤ E*H^2 := by
  have t := mul_le_mul h2 h4 hd (sq_nonneg E)
  by_contra! h
  have hc := pow_lt_pow_left₀ h (by positivity) (show (2:ℕ) ≠ 0 by decide)
  linarith

theorem test_mass_budget {m i : ℝ} (h : 6000000000 ≤ i) (e : i ≤ 1000000000000*m) :
    6/1000 ≤ m := by linarith

theorem test_normalized_field {a b c d : ℝ} (hc : 0 < c) (hcd : c ≤ d)
    (moment : a-4*c ≤ b-4*d) (guard : b ≤ 2*d) :
    a/c^2 ≤ b/d^2 := by
  have hd := hc.trans_le hcd
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  have w : 0 ≤ d^2-c^2 := by nlinarith
  linarith [mul_le_mul_of_nonneg_right moment (sq_nonneg d),
    mul_le_mul_of_nonneg_right guard w,mul_nonneg hd.le (sq_nonneg (d-c))]

theorem test_cycle_jensen {a b c x y : ℝ} (cost : a ≤ x^2) (next : b ≤ y^2)
    (localBound : 2*c ≤ a+b) : c ≤ (x^2+y^2)/2 := by
  linarith

theorem test_extra_rectangles {p u w t : ℝ} (hu : 0 ≤ u) (hp : u ≤ p)
    (cs : p^2 ≤ w)
    (trial : 1+384*u^4*(3*p)^2+768*u^6*(3*w)^2 ≤ t) :
    1+384*u^4*(3*u)^2+768*u^6*(3*u^2)^2 ≤ t := by
  have le : u^2 ≤ w := by nlinarith
  exact le_trans (add_le_add (add_le_add le_rfl (mul_le_mul_of_nonneg_left
    (pow_le_pow_left₀ (by positivity) (by linarith : 3*u ≤ 3*p) 2) (by positivity)))
    (mul_le_mul_of_nonneg_left (pow_le_pow_left₀ (by positivity)
    (by linarith : 3*u^2 ≤ 3*w) 2) (by positivity))) trial

theorem test_neutral_fraction {c d q : ℝ} (hc : 0 ≤ c) (_hd : 0 < d)
    (hq : q < 1) (num : c ≤ q) (den : 1-q ≤ d) :
    c/d ≤ q/(1-q) := by
  exact (div_le_div_of_nonneg_left hc (by linarith) den).trans
    (div_le_div_of_nonneg_right num (by linarith))

theorem test_layer_product (s : Finset ℕ) (f : ℕ → ℝ) (B : ℝ)
    (bound : ∀ i ∈ s, |f i| ≤ B) :
    |∏ i ∈ s, f i| ≤ B^s.card := by
  rw [Finset.abs_prod]
  simpa using Finset.prod_le_prod₀ (fun i _ => abs_nonneg (f i)) bound

theorem test_endpoint_transport {p Q y z w : ℝ} {a : ℕ}
    (hp : 0 < p) (h1 : p ≤ 1) (hy : 0 < y)
    (hq : 0 ≤ Q) (hc : Q ≤ 5/1000) (comp : Q ≤ 795/1000*y)
    (low : p^a*y ≤ z) (high : w ≤ (p^(4*a)*Q)/(1-p^(4*a)*Q)) :
    w < 4/5*z := by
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
    (hy : 0 ≤ y) (ha : 4 ≤ a) (h : Q ≤ 2*J^a*y) : Q ≤ 795/1000*y := by
  have p := support_order hj hu ha (by norm_num)
  linarith [mul_le_mul_of_nonneg_right p hy]

theorem test_all_sizes (p : ℝ) (Q y z : ℕ → ℝ) (hp : 0 < p) (h1 : p ≤ 1)
    (data : ∀ L ≥ 2, 0 < y L ∧ 0 ≤ Q L ∧ Q L ≤ 5/1000 ∧
       p^(L^2)*y L ≤ z L ∧ z (2*L) ≤ p^(4*L^2)*Q L/(1-p^(4*L^2)*Q L))
    (small : ∀ L ≥ 2, L < 24 → Q L ≤ 795/1000*y L)
    (large : ∀ L ≥ 24, ∃ J : ℝ, 0 ≤ J ∧ J ≤ 1/2 ∧ Q L ≤ 2*J^(L^2)*y L) :
    ∀ L ≥ 2, z (2*L) < 4/5*z L := by
  intro L h
  obtain ⟨a,b,c,d,e⟩ := data L h
  refine endpoint_transport hp h1 a b c ?_ d e
  by_cases k : L < 24
  · exact small L h k
  obtain ⟨J,f,g,i⟩ := large L (by omega)
  exact tail_input f g a.le (by nlinarith) i

theorem test_derivative_margin {n a b : ℝ} (hn : 44 ≤ n)
    (h : (n+1)*(a-3*(1162/1000)/n) ≤ n*b) :
    (n+1)*(a-357/100) ≤ n*(b-357/100) := by
  have pn : 0 < n := by linarith
  field_simp at h
  apply le_of_mul_le_mul_left _ pn
  nlinarith

theorem test_radius_growth (f : ℕ → ℝ) (N : ℕ) (hn : 44 ≤ N) (hs : 0 < f N)
    (step : ∀ k ≥ N, 0 < f k → ((k:ℝ)+1)*f k ≤ k*f (k+1)) :
    ∀ k ≥ N, 0 < f k ∧ (k:ℝ)*f N ≤ N*f k := by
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
    2*f N ≤ f (2*N) ∧ f N < f (2*N) := by
  have h := (radius_growth f N hn hs step (2*N) (by omega)).2
  push_cast at h
  have a : 2*f N ≤ f (2*N) := by
    apply le_of_mul_le_mul_left _ (show (0:ℝ) < N by exact_mod_cast (show 0<N by omega))
    linarith
  exact ⟨a,by linarith⟩

theorem test_rooted {seed r0 d r : ℝ} (h : Tree seed r0 d r)
    (start : seed ≤ ratio r0) : Derivation d r := by
  induction h with
  | init => exact .start start
  | push _ hx hy step ih => exact .time ih hx hy step
  | turn _ hx hy ha hb step ih => exact .turn ih hx hy ha hb step
  | extend _ _ hr hs hu hv h1 h2 ha hb hy hq step bud ih ir =>
    exact .side ih ir hr hs hu hv h1 h2 ha hb hy hq step bud

theorem test_seed_trace (D r0 m : ℝ) (u v r : ℕ → Box 3 → ℝ)
    (start : D ≤ 543/10000) (cap : exp (543/10000) ≤ ratio r0)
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
    (start : D ≤ 543/10000) (cap : exp (543/10000) ≤ ratio r0)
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
    w (n+1) ≤ (1/4)^(n+1) * (2/3)^n := by
  induction n with
  | zero => norm_num [start]
  | succ n ih =>
    rw [pow_succ _ (n+1),pow_succ (2/3:ℝ) n]
    have h := step (n+1)
    push_cast at h
    linarith [mul_nonneg (Nat.cast_nonneg (α:=ℝ) n) (hw (n+1+1))]

theorem test_two_blocks {a b d t x y : ℝ} (ha : a < t)
    (hb : b^2 ≤ (t-a)*(t-d)) :
    a*x^2 + 2*b*x*y + d*y^2 ≤ t*(x^2+y^2) := by
  apply le_of_mul_le_mul_left _ (sub_pos.mpr ha)
  linarith [sq_nonneg ((t-a)*x-b*y),mul_le_mul_of_nonneg_right hb (sq_nonneg y)]

theorem test_charge_from_trial {a p z : ℝ} (hp : 0 < p) (ha : 0 < a)
    (trial : p*(1-3*z) ≤ z*a) : p/(a+3*p) ≤ z := by
  rw [div_le_iff₀ (by positivity)]
  linarith

theorem test_sector_cost {a b k : ℝ} (ha : 0 < a) (hb : 0 < b)
    (ab : a ≤ k*b) (ba : b ≤ k*a) :
    |a-b|/(a+b) ≤ (k-1)/(k+1) := by
  have hk : 0 < k := pos_of_mul_pos_left (ha.trans_le ab) hb.le
  rw [div_le_div_iff₀ (by positivity) (by positivity)]
  rcases le_total a b with h|h
  · rw [abs_of_nonpos (by linarith : a-b ≤ 0)]
    linarith
  · rw [abs_of_nonneg (by linarith : 0 ≤ a-b)]
    linarith

end YM
