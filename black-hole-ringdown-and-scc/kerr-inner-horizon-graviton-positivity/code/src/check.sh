#!/bin/bash
set -euo pipefail
export COPYFILE_DISABLE=1
d=$(ssh linux-a 'mktemp -d /tmp/optics.XXXXXXXX')
[[ "$d" =~ ^/tmp/optics\.[A-Za-z0-9]{8}$ ]]
trap 'ssh linux-a "cd / && find $d -depth -delete && test ! -e $d" && echo "cleaned $d"' EXIT
tar -cf - src data lean logs prior controls records COVER_TABLE.md | ssh linux-a "cd $d && tar -xf - 2>/dev/null"
ssh linux-a "cd $d && bash -s" <<'REMOTE'
set -eu
ulimit -v 1100000
export TMPDIR="$PWD" PYTHONDONTWRITEBYTECODE=1
python3 -m venv verify-env
verify-env/bin/pip install --no-cache-dir python-flint==0.9.0
export PATH="$PWD/verify-env/bin:$PATH"
bash src/validate.sh
REMOTE
