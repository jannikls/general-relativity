import Waves
open Cert
set_option maxHeartbeats 0
set_option maxRecDepth 20000
namespace Cs8B
def P0 : M :=
  [
    [0, 69556541551920783360000000000000000000, -8205999276936975344474979441699532800, 533087465370116677330526658821836800, -12967430522687870094758065254278400, 160126670061621653913485281363968, -434989351145485585981065617216, 2564927500800000000000000000],
    [55019224367569339637760000000000000000000, -12916242861898799192203617641235064627200, 1251117131135513336654254248766082457600, -40373192727259924878473085022303411200, 619026183297754079215585433646769920, -1989275973607862039922148330030720, 13253226062484800000000000000000, 1907861883200000000000000000],
    [-5082303592178146309847133767422188644352000, 978705245754960510632304026905925743411200, -47134910138925323503600981169074365312000, 957010297182457745322145277274875433984, -3785164558958644179738962302611556608, 29227333564054646227181833080855808, 9840914308004685585981065617216],
    [255187967397506660544822203814948270215577600, -24456195325649983028007616527183549619507200, 739596879278413837445054392075868066952192, -3835548090400284311175214129088586540544, 35641823760218054134027804424863057920, 21750024198438506158826829967810944],
    [-4758230661046375966717694110368974086322995200, 285721537212389057726387620867752841955512320, -2182794899287605303237068348943886421903360, 25940958551187171295828275905299984866304, 26702468324540054844590330509356007168],
    [44141681587776999468123267655956505184499302400, -661423299545980881422881514588911859582976000, 11259814935288740037669688185624656225226752, 19668210867492201568721935504877207814656],
    [-83363225116280924505165373812389664058266009600, 2696179529135699313953725204072245949753221120, 8692292100493911452638056973143112112111616],
    [274405084259502116772632120875449701408081510400, 2134391195502513981389458445766831926814965760],
    [224657875359720002464830568001304905470436966400]
  ]
def priced := price 50599932048086722560000000000000000000 P0
theorem edge : four P0 (spin 28) 50599932048086722560000000000000000000 = true := by decide +kernel
theorem c5 : batch priced (spin 28) 5 1 4 = true := by decide +kernel
theorem c9 : batch priced (spin 28) 9 1 4 = true := by decide +kernel
theorem c13 : batch priced (spin 28) 13 1 4 = true := by decide +kernel
theorem c17 : batch priced (spin 28) 17 1 4 = true := by decide +kernel
theorem c21 : batch priced (spin 28) 21 1 4 = true := by decide +kernel
theorem c25 : batch priced (spin 28) 25 1 3 = true := by decide +kernel
theorem small (j : ℕ) (hl : 5 ≤ j) (hj : j < 28) : At priced (spin 28) j := by
  by_cases hk5 : j < 9
  · have eq : j = 5+1*((j-5)/1) := by omega
    rw [eq]
    exact atBatch _ _ _ _ _ c5 _ (by omega)
  by_cases hk9 : j < 13
  · have eq : j = 9+1*((j-9)/1) := by omega
    rw [eq]
    exact atBatch _ _ _ _ _ c9 _ (by omega)
  by_cases hk13 : j < 17
  · have eq : j = 13+1*((j-13)/1) := by omega
    rw [eq]
    exact atBatch _ _ _ _ _ c13 _ (by omega)
  by_cases hk17 : j < 21
  · have eq : j = 17+1*((j-17)/1) := by omega
    rw [eq]
    exact atBatch _ _ _ _ _ c17 _ (by omega)
  by_cases hk21 : j < 25
  · have eq : j = 21+1*((j-21)/1) := by omega
    rw [eq]
    exact atBatch _ _ _ _ _ c21 _ (by omega)
  by_cases hk25 : j < 28
  · have eq : j = 25+1*((j-25)/1) := by omega
    rw [eq]
    exact atBatch _ _ _ _ _ c25 _ (by omega)
  omega
def pricedL := child priced false
def pricedLL := child pricedL false
def pricedLLL := child pricedLL false
def pricedLLLL := child pricedLLL false
theorem goodpricedLLLL : OK pricedLLLL := leaf _ (by decide +kernel)
def pricedLLLR := child pricedLLL true
theorem goodpricedLLLR : OK pricedLLLR := leaf _ (by decide +kernel)
theorem goodpricedLLL : OK pricedLLL := Cert.split _ goodpricedLLLL goodpricedLLLR
def pricedLLR := child pricedLL true
theorem goodpricedLLR : OK pricedLLR := leaf _ (by decide +kernel)
theorem goodpricedLL : OK pricedLL := Cert.split _ goodpricedLLL goodpricedLLR
def pricedLR := child pricedL true
theorem goodpricedLR : OK pricedLR := leaf _ (by decide +kernel)
theorem goodpricedL : OK pricedL := Cert.split _ goodpricedLL goodpricedLR
def pricedR := child priced true
theorem goodpricedR : OK pricedR := leaf _ (by decide +kernel)
theorem goodpriced : OK priced := Cert.split _ goodpricedL goodpricedR
end Cs8B
#print axioms Cs8B.goodpriced
#print axioms Cs8B.small
