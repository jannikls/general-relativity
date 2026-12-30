/-
  Exact-rational skeleton of the evanescent-exchange theorem.  Lean 4 core only (no Mathlib).
  What is proved: the algebra that turns the horizon weights into the scheme factor and the exchange shadow,
  the vanishing of the physical vertices, and the coefficient tables.  What is NOT proved here: the analytic
  hypotheses (Frobenius expansions at w = +-1) and the field equations.  Those enter as hypotheses.
-/
namespace EvanescentLove

/-! ### 1. Horizon weights -/
def aP (l b : Rat) : Rat := -l/2 + b/2      -- b = 0 electric/tensor/scalar tide, b = 1/l magnetic/vector tide
def aM (l b : Rat) : Rat := -l/2 - b/2

theorem weight_sum (l b : Rat) : aP l b + aM l b = -l := by unfold aP aM; grind
theorem weight_diff (l b : Rat) : aP l b - aM l b = b := by unfold aP aM; grind
/-- magnetic weight in the form given by the Gauss connection formula -/
theorem weight_magnetic (l : Rat) (h : l ≠ 0) : aP l (1/l) = -(l^2-1)/(2*l) := by unfold aP; grind

/-! ### 2. Three-leg law.  f1, fm = f(1), f(-1);  g = f + c with c fixed by the overlap term. -/
theorem three_leg (f x W c : Rat) (hW : W ≠ 0)
    (hc : W*c = ((-W/2 + W*x/2)*f + (-W/2 - W*x/2)*(-f))) :
    f + c = f*(1+x) ∧ -f + c = -f*(1-x) := by
  have h : c = x*f := by grind
  constructor <;> grind

/-! ### 3. Exchange shadow.  r = residue, n = W12-J, Wp = J+W34, W = W12+W34, f = half overlap of (J;34).
     Ip = overlap derivative of the exchange, V = overlap coefficient of the counterterm. -/
theorem exchange_shadow (r n f x12 x34 W Wp Ip V : Rat) (hW : W ≠ 0) (hWp : Wp ≠ 0) (_hn : W = Wp + n)
    (hV : V = -(Wp*x34)*f) (hI : Ip = -r*f*(Wp*x34 - n*x12)) :
    -Ip/W + r*V/Wp = -(r*n*f*(x12+x34)/W) := by
  subst hV hI; grind

/-- The two overlap slopes cancel the common endpoint mean even in a noncentered frame. -/
theorem arbitrary_mean (r n f x12 x34 W Wp c : Rat) (hW : W ≠ 0) (hWp : Wp ≠ 0) (hn : W = Wp + n) :
    -(r*W*c - r*f*(Wp*x34 - n*x12))/W + r*(Wp*c - Wp*x34*f)/Wp = -(r*n*f*(x12+x34)/W) := by
  have hc : -(r*W*c - r*f*(Wp*x34 - n*x12))/W + r*(Wp*c - Wp*x34*f)/Wp =
      -(-r*f*(Wp*x34 - n*x12))/W + r*(-(Wp*x34)*f)/Wp := by grind
  rw [hc]
  exact exchange_shadow r n f x12 x34 W Wp _ _ hW hWp hn rfl rfl

/-- Without evanescent exchange the master formula gives the bare factor. -/
theorem scheme_law (F1 ap am W : Rat) :
    -F1 + (-ap*F1 - am*(-F1))/W = -F1*(1 + (ap-am)/W) := by grind

/-! ### 4. Physical channels have no residue: the vertices vanish identically on S^2. -/
theorem physical_scalar_vertex (LJ L1 L2 : Rat) (h1 : L1 ≠ 0) (h2 : L2 ≠ 0) :
    4*((L1+L2-LJ)/2) + (LJ-L1-L2)/(L1*L2)*(2*L1*L2) = 0 := by grind
theorem physical_vector_vertex (LJ L1 L2 : Rat) (h1 : LJ ≠ 0) (h2 : L2 ≠ 0) :
    4*((LJ+L2-L1)/2) + (L1-LJ-L2)/(LJ*L2)*(2*LJ*L2) = 0 := by grind

/-! ### 5. Quadrupole constants from the hand-derived harmonics (J = 2, all ranks 2) -/
def RT : Rat := -96/35
def RV : Rat := -864/35
/-- vector: (x12+x34)/(8W) RV^2 /(M_V) * (1/15)^2/(1/5) * (1/3)^2, then b -> (2/3)B and |S|^2 = |C|^2/2, two pairings of four -/
theorem vector_constant :
    (1/3)/(8*8) * RV^2 / 8 * ((1/15)^2/(1/5)) * (1/9) * (4/9) * (1/2) * (2/4) = 2/18375 := by decide +kernel
/-- scalar: residues -(2/15) tr, norm 2/15, M_S = 192 ; 8 assignments per pairing, 24 in total -/
theorem scalar_constant :
    (1/3)/(8*8) * RV^2 / 192 * ((2/15)^2/(2/15)) * (16/81) * (3/24) * (1/1) = 1/18375 := by decide +kernel
/-- tensor E E | B B : dual of the EE functional inserted into the BB functional (real magnetic tides) -/
theorem tensor_constant :
    (1/6)/(8*8) * RT^2 * (4/15) * (1/9) * (4/9) = 128/496125 := by decide +kernel

/-- 3x3 traceless symmetric matrices: 6 tr(E^2B^2) = |C|^2 + (E:E)(B:B) + 2(E:B)^2 ; t = tr(E^2B^2). Gives the three tensor entries. -/
theorem tensor_split (t c a b : Rat) (h : 6*t = c + a + 2*b) :
    (128/496125)/4 * (t - (7/24)*a) = (16/1488375)*c + (-(4/496125))*a + (32/1488375)*b := by grind

/-! ### 6. Channel tables: MS = law * sym + T + V + S, structure by structure -/
structure Row where
  law : Rat
  sym : Rat
  ms  : Rat
  t   : Rat
  v   : Rat
  s   : Rat
def Row.ok (r : Row) : Bool := r.ms == r.law*r.sym + r.t + r.v + r.s
def table : List Row := [
  ⟨(5/4), (0), (11/165375), (2/165375), (0), (1/18375)⟩,  -- B2B2B2B2 : ab ab cd cd
  ⟨(7/6), (208/1002375), (537104/2210236875), (128/281302875), (0), (8/17364375)⟩,  -- B2B2B3B3 : ab ab ijk ijk
  ⟨(7/6), (-16/66825), (-41336/147349125), (-16/13395375), (0), (0)⟩,  -- B2B2B3B3 : ab bc aij cij
  ⟨(7/6), (-32/200475), (-5018/27064125), (326/843908625), (0), (8/18753525)⟩,  -- B2B2B3B3 : ab cd abi cdi
  ⟨(9/8), (64/2835), (12596/496125), (-4/496125), (0), (0)⟩,  -- E2E2B2B2 : ab ab cd cd
  ⟨(9/8), (-64/2835), (-37768/1488375), (32/1488375), (0), (0)⟩,  -- E2E2B2B2 : ab cd ab cd
  ⟨(9/8), (-608/42525), (-23762/1488375), (16/1488375), (2/18375), (0)⟩,  -- E2E2B2B2 : comm
  ⟨(1), (208/1002375), (208/1002375), (0), (0), (0)⟩,  -- E2E2E3E3 : ab ab ijk ijk
  ⟨(1), (-16/66825), (-16/66825), (0), (0), (0)⟩,  -- E2E2E3E3 : ab bc aij cij
  ⟨(1), (-32/200475), (-32/200475), (0), (0), (0)⟩,  -- E2E2E3E3 : ab cd abi cdi
  ⟨(43/40), (-256/3274425), (-1376/16372125), (0), (0), (0)⟩,  -- E2E2B2B4 : ae be cd abcd
  ⟨(43/40), (256/3274425), (1376/16372125), (0), (0), (0)⟩,  -- E2E2B2B4 : ab ce ed abcd
  ⟨(16/15), (304/779625), (6433312/15471658125), (0), (-32/281302875), (0)⟩,  -- E2E2B3B3 : ab ab ijk ijk
  ⟨(16/15), (-16/17325), (-203072/206288775), (0), (64/93767625), (0)⟩,  -- E2E2B3B3 : ab bc aij cij
  ⟨(16/15), (32/467775), (224912/3094331625), (0), (-16/56260575), (0)⟩,  -- E2E2B3B3 : ab cd abi cdi
  ⟨(13/12), (-512/1403325), (-24916/63149625), (88/281302875), (4/10418625), (0)⟩,  -- E2E3B2B3 : ab ijk ab ijk
  ⟨(13/12), (32/1002375), (566012/15471658125), (-64/281302875), (116/52093125), (0)⟩,  -- E2E3B2B3 : ab aij bc cij
  ⟨(13/12), (9376/7016625), (455452/315748125), (-176/281302875), (-236/52093125), (0)⟩,  -- E2E3B2B3 : ab cij bc aij
  ⟨(13/12), (512/1403325), (27208/68762925), (4/93767625), (4/10418625), (0)⟩,  -- E2E3B2B3 : ab abi cd cdi
  ⟨(13/12), (-128/155925), (-549818/618866325), (88/281302875), (2/3472875), (0)⟩,  -- E2E3B2B3 : ab cdi cd abi
  ⟨(11/10), (304/779625), (66982/156279375), (0), (-2/6251175), (0)⟩,  -- E3E3B2B2 : ijk ijk ab ab
  ⟨(11/10), (-16/17325), (-10564/10418625), (0), (4/2083725), (0)⟩,  -- E3E3B2B2 : aij cij ab bc
  ⟨(11/10), (32/467775), (2327/31255875), (0), (-1/1250235), (0)⟩  -- E3E3B2B2 : abi cdi ab cd
]
theorem table_ok : table.all Row.ok = true := by decide +kernel

/-! ### 7. The minimal-subtraction ratios and their distance from 9/8 -/
theorem ratio_comm : (-(23762/1488375) : Rat)/(-(608/42525)) = 11881/10640 := by decide +kernel
theorem gap_comm  : (9/8 : Rat) - 11881/10640 = (16/1488375 + 2/18375)/(608/42525) := by decide +kernel
theorem gap_EEBB  : (9/8 : Rat) - 3149/2800 = (4/496125)/(64/2835) := by decide +kernel
theorem gap_EB2   : (9/8 : Rat) - 4721/4200 = (32/1488375)/(64/2835) := by decide +kernel

end EvanescentLove
#print axioms EvanescentLove.exchange_shadow
#print axioms EvanescentLove.three_leg
#print axioms EvanescentLove.table_ok
#print axioms EvanescentLove.vector_constant

#print axioms EvanescentLove.arbitrary_mean
