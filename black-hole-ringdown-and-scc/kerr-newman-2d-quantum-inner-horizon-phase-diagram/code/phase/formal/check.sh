set -eu
awk '/^theorem / {print "#print axioms Corner."$2}' Cone.lean > Axioms.inc
cat Cone.lean Axioms.inc > Checked.lean
bash lean.sh --version
bash lean.sh Checked.lean
