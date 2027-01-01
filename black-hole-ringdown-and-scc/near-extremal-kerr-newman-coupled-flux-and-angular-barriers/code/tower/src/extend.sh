#!/bin/bash
set -eu
[ "$(uname)" != Linux ] || ulimit -v 620000
"$py" match.py 512 0 10 70 23 .42
"$py" match.py 512 1 12 70 23 .42
"$py" match.py 512 1 14 70 23 .42
