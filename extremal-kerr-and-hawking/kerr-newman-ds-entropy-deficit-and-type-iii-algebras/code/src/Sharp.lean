import Mathlib
namespace Sharp
set_option maxHeartbeats 5000000
set_option maxRecDepth 8192
noncomputable section
def B (n : ℕ) (t : ℝ) := 1-t^(n+2)
def D (n : ℕ) (t : ℝ) := 1-t^n
def A (n : ℕ) (t : ℝ) := B n t*D n t +
    (n+2:ℝ)*t^(n+2)*D n t-n*t^n*B n t
def L (n : ℕ) (t : ℝ) := (D n t)^2*(1-t^(n+1))
def C (n : ℕ) (t : ℝ) := (n+1:ℝ)*B n t*D n t*(1-t^(n+1))-(1+t^(n+1))*A n t
def Edge (n : ℕ) (t : ℝ) := (B n t)^(n+1)-(D n t)^(n+1)*(1+t^(n+1))^2
def Strict (n : ℕ) (t : ℝ) := (A n t)^2*(C n t)^(n-1)-(n:ℝ)^(n-1)*(L n t)^(n+1)

theorem A_D5 {t : ℝ} (h : 0 < t) (u : t < 1) : 0 < A 2 t := by
  have ht := sub_pos.mpr u
  have eq : A 2 t = 1*(1-t)^3*(1*t^1+1)^3 := by
    norm_num [B,D,A,L,C,Edge,Strict]
    ring
  rw [eq]
  positivity

theorem C_D5 {t : ℝ} (h : 0 < t) (u : t < 1) : 0 < C 2 t := by
  have ht := sub_pos.mpr u
  have eq : C 2 t = 2*(1*t^4+1*t^3+3*t^2+1*t^1+1)^1*(1*t^1+1)^2*(1-t)^3 := by
    norm_num [B,D,A,L,C,Edge,Strict]
    ring
  rw [eq]
  positivity

theorem Edge_D5 {t : ℝ} (h : 0 < t) (u : t < 1) : 0 < Edge 2 t := by
  have ht := sub_pos.mpr u
  have eq : Edge 2 t = 1*(1*t^1)^2*(3*t^2+2*t^0*(1-t)+1)^1*(1-t)^3*(1*t^1+1)^3 := by
    norm_num [B,D,A,L,C,Edge,Strict]
    ring
  rw [eq]
  positivity

theorem Strict_D5 {t : ℝ} (h : 0 < t) (u : t < 1) : 0 < Strict 2 t := by
  have ht := sub_pos.mpr u
  have eq : Strict 2 t = 2*(1*t^1)^3*(1*t^1+1)^6*(1-t)^9 := by
    norm_num [B,D,A,L,C,Edge,Strict]
    ring
  rw [eq]
  positivity

theorem A_D6 {t : ℝ} (h : 0 < t) (u : t < 1) : 0 < A 3 t := by
  have ht := sub_pos.mpr u
  have eq : A 3 t = 1*(1*t^1+1)^1*(1*t^4+2*t^3+4*t^2+2*t^1+1)^1*(1-t)^3 := by
    norm_num [B,D,A,L,C,Edge,Strict]
    ring
  rw [eq]
  positivity

theorem C_D6 {t : ℝ} (h : 0 < t) (u : t < 1) : 0 < C 3 t := by
  have ht := sub_pos.mpr u
  have eq : C 3 t = 1*(1*t^1+1)^1*(3*t^8+6*t^7+12*t^6+18*t^5+22*t^4+18*t^3+12*t^2+6*t^1+3)^1*(1-t)^3 := by
    norm_num [B,D,A,L,C,Edge,Strict]
    ring
  rw [eq]
  positivity

theorem Edge_D6 {t : ℝ} (h : 0 < t) (u : t < 1) : 0 < Edge 3 t := by
  have ht := sub_pos.mpr u
  have eq : Edge 3 t = 1*(1*t^1)^3*(2*t^8+4*t^7+6*t^6+6*t^5+7*t^4+6*t^3+6*t^2+4*t^1+2)^1*(2*t^2+3*t^1+2)^1*(1-t)^4 := by
    norm_num [B,D,A,L,C,Edge,Strict]
    ring
  rw [eq]
  positivity

theorem Strict_D6 {t : ℝ} (h : 0 < t) (u : t < 1) : 0 < Strict 3 t := by
  have ht := sub_pos.mpr u
  have eq : Strict 3 t = 1*(1*t^1)^4*(1*t^4+8*t^3+10*t^2+8*t^1+1)^1*(6*t^12+24*t^11+72*t^10+144*t^9+241*t^8+320*t^7+358*t^6+320*t^5+241*t^4+144*t^3+72*t^2+24*t^1+6)^1*(1*t^1+1)^4*(1-t)^12 := by
    norm_num [B,D,A,L,C,Edge,Strict]
    ring
  rw [eq]
  positivity

theorem A_D7 {t : ℝ} (h : 0 < t) (u : t < 1) : 0 < A 4 t := by
  have ht := sub_pos.mpr u
  have eq : A 4 t = 1*(1*t^4+3*t^2+1)^1*(1-t)^3*(1*t^1+1)^3 := by
    norm_num [B,D,A,L,C,Edge,Strict]
    ring
  rw [eq]
  positivity

theorem C_D7 {t : ℝ} (h : 0 < t) (u : t < 1) : 0 < C 4 t := by
  have ht := sub_pos.mpr u
  have eq : C 4 t = 2*(2*t^10+2*t^9+6*t^8+6*t^7+12*t^6+9*t^5+12*t^4+6*t^3+6*t^2+2*t^1+2)^1*(1*t^1+1)^2*(1-t)^3 := by
    norm_num [B,D,A,L,C,Edge,Strict]
    ring
  rw [eq]
  positivity

theorem Edge_D7 {t : ℝ} (h : 0 < t) (u : t < 1) : 0 < Edge 4 t := by
  have ht := sub_pos.mpr u
  have eq : Edge 4 t = 1*(1*t^1)^4*(5*t^12+2*t^10*(1-t)+18*t^10+10*t^8*(1-t)+30*t^8+20*t^6*(1-t)+29*t^6+20*t^4*(1-t)+20*t^4+10*t^2*(1-t)+10*t^2+2*t^0*(1-t)+3)^1*(1-t)^5*(1*t^1+1)^5 := by
    norm_num [B,D,A,L,C,Edge,Strict]
    ring
  rw [eq]
  positivity

theorem Strict_D7 {t : ℝ} (h : 0 < t) (u : t < 1) : 0 < Strict 4 t := by
  have ht := sub_pos.mpr u
  have eq : Strict 4 t = 8*(1*t^1)^5*(4*t^30+40*t^29+200*t^28+680*t^27+2020*t^26+4798*t^25+10530*t^24+19920*t^23+35320*t^22+55900*t^21+83449*t^20+113190*t^19+145305*t^18+171050*t^17+190845*t^16+195998*t^15+190845*t^14+171050*t^13+145305*t^12+113190*t^11+83449*t^10+55900*t^9+35320*t^8+19920*t^7+10530*t^6+4798*t^5+2020*t^4+680*t^3+200*t^2+40*t^1+4)^1*(1*t^1+1)^10*(1-t)^15 := by
    norm_num [B,D,A,L,C,Edge,Strict]
    ring
  rw [eq]
  positivity

end
end Sharp
