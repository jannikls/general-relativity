#!/bin/bash
set -euo pipefail
# Inventory a newly computed tree without overwriting the archived evidence.
test -d result/256 && test -d result/512
shasum -a 256 src/*.py src/*.cpp src/gravity/*.cpp src/*.hpp src/*.sh data/gravity/* result/{256,512}/*.txt
