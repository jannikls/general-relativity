#!/usr/bin/env bash
set -eu
bin="${LEAN_BIN:-lean}"
"$bin" --version > version.log
grep -q 'version 4.37.1,' version.log
"$bin" -j1 "${1:-Cert}.lean" > "${1:-Cert}.log" 2>&1
