import Crown
import Cert
import Spin
import Numbers
example : Crown.response 2 4 1 = 16 := by norm_num [Crown.explicitTail]
example : Crown.disc 1 0 = 4 := by norm_num [Crown.disc]
example : Cert.el 25 1600 1780 3 = 5476/2 := by norm_num [Cert.ex_el]
example : Cert.phase (Cert.energy (1/4)) (Cert.flux (1/4)) = -836 := by norm_num [Cert.total_phase]
example : 4-2*Real.sqrt 3 < 535898/1000000 := by nlinarith [Real.sq_sqrt (by norm_num : (0:ℝ) ≤ 3)]
example : Checks.love (-13488/25) = 0 := by norm_num [Checks.love]
