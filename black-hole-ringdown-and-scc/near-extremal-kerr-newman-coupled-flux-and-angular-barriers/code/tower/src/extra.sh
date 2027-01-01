#!/bin/bash
set -eu
[ "$(uname)" != Linux ] || ulimit -v 620000
for spec in '256 2 3 54 20' '512 2 3 66 23' '256 2 4 54 20' '512 2 4 66 23' '512 0 8 84 26' '512 1 10 84 26'; do
  "$py" match.py $spec .31
done
