import Mathlib
set_option maxHeartbeats 3000000
namespace YM
noncomputable section

def remNum (s : ℝ) := -(81*s^8+54*s^7-36*s^6-54*s^5-18*s^4-30*s^3-24*s^2+6*s+5)
def remDen (s : ℝ) := 36*s^4*(s+1)^2*(3*s^2-1)^2

theorem sturmSign (s : ℝ) (hs : 577/1000 ≤ s) :
    0 ≤ 200 * remNum s + 11 * remDen s := by
  have ha : 0 ≤ s-1/2 := by linarith
  by_cases h : s ≤ 1
  · have hb : 0 ≤ 1-s := by linarith
    have e : 200 * remNum s + 11 * remDen s =
      (901964)*(s-1/2)^0*(1-s)^10 +
      (15358304)*(s-1/2)^1*(1-s)^9 +
      (104045376)*(s-1/2)^2*(1-s)^8 +
      (388778496)*(s-1/2)^3*(1-s)^7 +
      (906214080)*(s-1/2)^4*(1-s)^6 +
      (1389216768)*(s-1/2)^5*(1-s)^5 +
      (1422154752)*(s-1/2)^6*(1-s)^4 +
      (958500864)*(s-1/2)^7*(1-s)^3 +
      (405147648)*(s-1/2)^8*(1-s)^2 +
      (96370688)*(s-1/2)^9*(1-s)^1 +
      (9764864)*(s-1/2)^10*(1-s)^0 := by unfold remNum remDen; ring
    rw [e]
    positivity
  have hc : 0 ≤ s-1 := by linarith
  by_cases j : s ≤ 7/5
  · have hd : 0 ≤ 7/5-s := by linarith
    have e : 200 * remNum s + 11 * remDen s =
      (1455078125/16)*(s-1)^0*(7/5-s)^10 +
      (1837890625/2)*(s-1)^1*(7/5-s)^9 +
      (8084765625/2)*(s-1)^2*(7/5-s)^8 +
      (40396640625/4)*(s-1)^3*(7/5-s)^7 +
      (125181609375/8)*(s-1)^4*(7/5-s)^6 +
      (61493071875/4)*(s-1)^5*(7/5-s)^5 +
      (18751993125/2)*(s-1)^6*(7/5-s)^4 +
      (13433656875/4)*(s-1)^7*(7/5-s)^3 +
      (11568055125/16)*(s-1)^8*(7/5-s)^2 +
      (714328055/4)*(s-1)^9*(7/5-s)^1 +
      (48346859)*(s-1)^10*(7/5-s)^0 := by unfold remNum remDen; ring
    rw [e]
    positivity
  have he : 0 ≤ s-7/5 := by linarith
  have e : 200 * remNum s + 11 * remDen s =
      (49507183616/9765625)*(s-7/5)^0 +
      (31220385408/390625)*(s-7/5)^1 +
      (2644733904/3125)*(s-7/5)^2 +
      (46036068576/15625)*(s-7/5)^3 +
      (16168252608/3125)*(s-7/5)^4 +
      (16840975536/3125)*(s-7/5)^5 +
      (443391804/125)*(s-7/5)^6 +
      (7464096/5)*(s-7/5)^7 +
      (1945728/5)*(s-7/5)^8 +
      (57024)*(s-7/5)^9 +
      (3564)*(s-7/5)^10 := by unfold remNum remDen; ring
  rw [e]
  positivity

def hCorr (s : ℝ) := (3*s^2 - 1)*(5*s^5 + 15*s^4 + 14*s^3 + 8*s^2 + 4*s + 2)/(18*s^5*(s + 1)^3)
def kCorr (s : ℝ) := (135*s^9 + 480*s^8 + 588*s^7 + 402*s^6 + 231*s^5 + 172*s^4 + 94*s^3 + 58*s^2 + 44*s + 16)/(54*s^7*(s + 1)^4)

theorem partnerSign (s : ℝ) (hs : 1/2 ≤ s) :
    hCorr s ^ 2 ≤ kCorr s := by
  have hp : 0 < s := by linarith
  have ha : 0 ≤ s-1/2 := by linarith
  have e : kCorr s - hCorr s ^ 2 =
      ((2552897/16384)*(s-1/2)^0 +
      (8656157/4096)*(s-1/2)^1 +
      (51712547/4096)*(s-1/2)^2 +
      (24517873/512)*(s-1/2)^3 +
      (135802553/1024)*(s-1/2)^4 +
      (72764835/256)*(s-1/2)^5 +
      (122958067/256)*(s-1/2)^6 +
      (10238999/16)*(s-1/2)^7 +
      (42632539/64)*(s-1/2)^8 +
      (8528275/16)*(s-1/2)^9 +
      (5117345/16)*(s-1/2)^10 +
      (277137/2)*(s-1/2)^11 +
      (162987/4)*(s-1/2)^12 +
      (7245)*(s-1/2)^13 +
      (585)*(s-1/2)^14) / (324*s^10*(s + 1)^6) := by
    unfold hCorr kCorr
    field_simp
    ring
  rw [← sub_nonneg, e]
  positivity

theorem partnerRemainder (s a : ℝ) (hs : 1/2 ≤ s) (ha : 1 ≤ a) :
    0 ≤ a * kCorr s - hCorr s ^ 2 := by
  have h := partnerSign s hs
  nlinarith [mul_nonneg (sub_nonneg.mpr ha) (le_trans (sq_nonneg _) h)]

theorem riccati (s : ℝ) (hs : 0 < s) (hx : 0 < 3*s^2-1) :
    let r := -(9*s^4+6*s^3+1)/(6*s^2*(s+1)*(3*s^2-1))
    let g := -2*(3*s^4+3*s^3+2*s^2+s+1)/(3*s^4*(s+1)^2)
    4*(remNum s / remDen s) - 4*r^2 = g ∧
    g - 2*(3*s^2-3)*s/(3*s^2-1)*hCorr s = -5/3 := by
  dsimp
  unfold remNum remDen hCorr
  constructor
  · have hh : 1 - s^2*6 + s^4*9 ≠ 0 := by
      rw [show 1 - s^2*6 + s^4*9 = (3*s^2-1)^2 by ring]
      exact pow_ne_zero _ hx.ne'
    field_simp
    ring_nf
    field_simp [hh]
    ring
  · field_simp
    ring
end
end YM
