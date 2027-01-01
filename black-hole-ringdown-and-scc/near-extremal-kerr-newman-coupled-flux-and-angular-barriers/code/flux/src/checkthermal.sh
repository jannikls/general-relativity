#!/bin/bash
set -eu
py=${py:-python3}
for bits in 256 512; do BITS=$bits NT=104 "$py" thermal.py; done
