#!/bin/bash
set -eu
ulimit -c 0
export TMPDIR="$PWD"
base=${BASE:?Set BASE to the directory containing m and elan}
tc=$base/elan/toolchains/leanprover--lean4---v4.37.1
export LEAN_PATH="$base/m/.lake/build/lib/lean:$(echo "$base"/m/.lake/packages/*/.lake/build/lib/lean | tr ' ' ':')"
"$tc/bin/lean" --version
"$tc/bin/lean" -j1 -M 2450 "$1"
