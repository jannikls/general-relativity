import Runs
open Bridge Runs
set_option maxHeartbeats 1000000
example : valid {alphaBox256 with direct := (0,20,1139699999999) :: alphaBox256.direct.tail} = true := by decide +kernel
example : valid {alphaBox512 with translated := (0,10,4953599999999) :: alphaBox512.translated.tail} = true := by decide +kernel
example : valid {betaBox256 with translated := betaBox256.translated.set 10 (100,120,1138599999999)} = true := by decide +kernel
example : valid {betaBox512 with direct := (0,21,1139700000000) :: betaBox512.direct.tail} = true := by decide +kernel
example : valid {gammaBox256 with gain := losses gammaBox256 + 559999999999, net := 559999999999} = true := by decide +kernel
example : valid {gammaBox512 with net := gammaBox512.gain - losses gammaBox512 + 6} = true := by decide +kernel
