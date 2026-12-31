#!/usr/bin/env bash
set -eu
L=${LEAN_BIN:-lean}
"$L" --version | grep 'version 4.37.1,'
"$L" -j4 "$1"
