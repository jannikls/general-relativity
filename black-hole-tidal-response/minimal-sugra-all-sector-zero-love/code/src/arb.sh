#!/bin/sh
set -eu
export OPENBLAS_NUM_THREADS=1
for bits in 256 512; do
  /usr/bin/env python -u replay.py "$bits"
done
