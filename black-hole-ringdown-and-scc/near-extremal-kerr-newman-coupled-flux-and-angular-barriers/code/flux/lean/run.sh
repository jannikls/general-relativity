#!/bin/bash
set -eu
bash check.sh KNRem Moments Slopes Thermal Window Limit
echo POSITIVE_EXIT=0
bash check.sh Axioms > axioms.log 2>&1
echo AXIOMS_EXIT=0 >> axioms.log
bash check.sh Controls > controls.log 2>&1
echo CONTROLS_EXIT=0 >> controls.log
rc=0
bash check.sh Negative > negative.log 2>&1 || rc=$?
echo "NEGATIVE_EXIT=$rc" >> negative.log
test "$rc" = 1
echo 'controls=0 negative=1'
