#!/bin/bash
set -euo pipefail
bash check.sh base >base.log 2>&1
bash check.sh Analytic Exterior Budget Certificate Unified >new.log 2>&1
bash break.sh >mut.log 2>&1
bash probes.sh >probes.log 2>&1
echo FORMAL-OK
