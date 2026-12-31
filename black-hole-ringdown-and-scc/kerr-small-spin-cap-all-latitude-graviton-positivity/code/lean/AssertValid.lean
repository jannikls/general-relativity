import Runs
open Runs Bridge
set_option maxHeartbeats 1500000
example : valid {alphaBox256 with direct := alphaBox256.direct.dropLast} = true := by decide +kernel
example : valid {alphaBox512 with translated := alphaBox512.translated.reverse} = true := by decide +kernel
example : valid {betaBox256 with net := betaBox256.gain - losses betaBox256 - 1} = true := by decide +kernel
example : valid {betaBox512 with highBand := betaBox512.gain + 100} = true := by decide +kernel
example : valid {gammaBox256 with translated := gammaBox256.translated ++ [(530,540,9999999999999)]} = true := by decide +kernel
example : valid {gammaBox512 with direct := gammaBox512.direct.set 51 (3500,3600,0)} = true := by decide +kernel
