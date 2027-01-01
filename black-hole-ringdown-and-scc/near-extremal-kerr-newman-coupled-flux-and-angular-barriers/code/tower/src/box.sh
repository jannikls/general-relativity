#!/bin/bash
set -eu
[ "$(uname)" != Linux ] || ulimit -v 620000
for b in 256 512; do
    "$py" box.py "$b"
    "$py" cone.py "$b"
done
