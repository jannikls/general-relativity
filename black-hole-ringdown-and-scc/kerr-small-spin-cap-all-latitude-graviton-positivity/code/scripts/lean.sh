#!/bin/bash
set -euo pipefail
export TMPDIR="$PWD"
export LEAN_PATH="$PWD:${LEAN_PATH:?set LEAN_PATH to the Mathlib environment}"
L=${LEAN_BIN:-lean}
"$L" --version | grep -F 'version 4.37.1,'
for x in "$@"; do
 sha256sum "$x.lean"
 if [[ $x != Reject && $x != LedgerNegative && $x != AssertValid ]];then
  "$L" -j2 -DwarningAsError=true -o "$x.olean" "$x.lean"
  echo "accepted $x"
 else
  rc=0
  "$L" -j2 "$x.lean" >Rejected.log 2>&1 || rc=$?
  cat Rejected.log
  test "$rc" = 1
  grep -qE "^${x}[.]lean:[0-9]+:[0-9]+: error:" Rejected.log
  if grep -Eiq 'unexpected token|unknown identifier|unknown module|maximum number of errors|timeout' Rejected.log;then exit 2;fi
 fi
done
