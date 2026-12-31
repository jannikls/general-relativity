import Mathlib.Tactic.Linarith

theorem starLower (c b e d j : ℤ) (h : 2*b ≤ c) (g : 2*d ≤ e) (l : 0 < j) :
    2*(b+d-j) < c+e-2 := by omega

theorem starTop (c b e d j : ℤ) (h : 2*b ≤ c) (g : 2*d ≤ e) (l : 0 ≤ j)
    (t : 2*(b+d-j) = c+e) : j = 1 ∧ c = 2*b ∧ e = 2*d := by omega

theorem starTopFour (c b e d j : ℤ) (h : 4*b ≤ c) (g : 4*d ≤ e) (l : 0 ≤ j)
    (t : 4*(b+d-j) = c+e) : j = 0 ∧ c = 4*b ∧ e = 4*d+1 := by omega

theorem adjointLoss (c b j : ℤ) (h : 2*b ≤ c) (l : j ≥ 1) :
    2*(b-j) < c-2 := by omega

theorem grLoss (c b r : ℤ) (h : 2*b ≤ c) (g : r ≤ -1) :
    2*(b+r) < c-2 := by omega

theorem commutedTransport (c b : ℤ) (h : 2*b ≤ c) : 2*((b+1)-1) < c := by omega

theorem evenCost (a : ℤ) (hp : 0 < 2*a) : 3 ≤ 2*a := by omega

theorem improvedCost (a : ℤ) (hp : 0 < 2*a) (h : 2*a ≠ 2) : 5 ≤ 2*a := by omega

theorem sourceCone (b c : ℤ) (h : b ≤ 1) (g : 2 ≤ c) : 3*b ≤ c := by omega

theorem improvedSource (b c : ℤ) (h : b ≤ 1) (g : 0 ≤ c) (l : b = 1 → 4 ≤ c) :
    5*b ≤ c := by omega

theorem recursion (b d c e : ℤ) (h : 2*b ≤ c) (g : d ≤ 1) (l : 2 ≤ e) :
    2*(b+d) < c+e := by omega

theorem equalitySource (b d c e : ℤ) (h : 2*b ≤ c) (g : d ≤ 1) (l : 2 ≤ e)
    (t : 2*(b+d) = c+e) : e = 3 ∧ d = 1 ∧ 2*b = c := by omega

theorem generatorShift (b c : ℤ) (h : 2*b ≤ c+2) :
    2*(b-1) < c := by omega

theorem truncation (c b B : ℤ) (h : b ≤ B) (g : c = 2*b) : c < 2*B := by omega

theorem tiltSurvives (a b : ℤ) (hb : b = 1) (ha : a = 2) :
    a - 2*b = 1 := by omega

theorem oddImpossible (i j m n : ℤ) (h : 2*(i-j) = 4*m) (g : i+j = 2*n+2) :
    False := by omega

theorem mixedCharges (i j : ℤ) (h : i+j = 1) : 2*(i-j) ≠ 0 ∧
    2*(i-j) ≠ 4 ∧ 2*(i-j) ≠ -2 := by omega

theorem rationalParity (p q : ℤ) (h : p-q = 1) : p%2 = q%2 := by omega

theorem traceWeight (p q d : ℕ) (h : 2*(p+q)+d = 2) (g : 0 < p+q) :
    p ≠ q ∧ d = 1 := by omega

theorem neutralCharge (p q : ℤ) (h : 2*(p-q) = 0) : p=q+1 := by omega

theorem positiveDegreeDrop (a b c d : ℕ) (hab : a ≤ b) (hc : c < a) (hd : d < a) :
    c+d < a+b-2 := by omega

theorem constantDiagonal (a b : ℕ) (h : a+b=0) : a=0 ∧ b=1 := by omega

theorem derivativeTooSmall (a b : ℕ) (h : a ≤ b) (g : b ≤ a) : False := by omega

theorem latticeShift (j i : ℤ) (h : j+2*i = -1) (k : ℤ) :
    (j+2*k ≤ -1 ↔ k < i) := by omega

theorem tripleMinimum (a b c : ℕ) (h : 4 ≤ a) (g : 4 ≤ b) (u : 4 ≤ c) :
    13 ≤ a+b+c := by omega

theorem exactTriple (a b c : ℕ) (h : 4 ≤ a) (g : 4 ≤ b) (u : 4 ≤ c)
    (t : a+b+c ≤ 12) : a=4 ∧ b=4 ∧ c=5 := by omega

theorem orderEight (d : ℤ) (h : 4*(d-1) ≤ 8-2) : d ≤ 1 := by omega

theorem orderTen (d : ℤ) (h : 4*(d-1) ≤ 10-2) : d ≤ 2 := by omega

theorem orderTwelve (d : ℤ) (h : 4*(d-1) ≤ 12-2) : d ≤ 2 := by omega

theorem orderFourteen (d : ℤ) (h : 3*(d-1) ≤ 14-2) : d ≤ 4 := by omega

theorem orderSixteen (d : ℤ) (h : 3*(d-1) ≤ 16-2) : d ≤ 4 := by omega

theorem strictCut (d w : ℤ) : 4*(d-1) > w-2 ↔ d ≥ (w-2)/4+3 := by omega

theorem gapContact (d n : ℤ) (h : d-1 ≤ n-2) : d < n-1 := by omega

theorem degreeVolume (a b : ℕ) (h : a ≤ 14) (g : b ≤ 4) : a+b ≤ 17 := by omega

theorem sixBlind (d : ℤ) (h : d-1 ≤ 19-2) (g : 18 ≤ d) : False := by omega

theorem stationaryPole (m j : ℤ) (hm : j ≤ 2*m) : j < 2*m+0 := by omega

theorem grLatticeTest (j : ℤ) (h : 2*j ≤ 0) : j < 0 := by omega

theorem fixedOffset (c m : ℤ) (hm : c < m) : m+c < 2*m-1 := by omega
