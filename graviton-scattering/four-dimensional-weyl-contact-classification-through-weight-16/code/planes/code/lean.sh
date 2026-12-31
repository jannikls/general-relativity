#!/usr/bin/env bash
set -eu
L=${LEAN:-lean}
"$L" --version | grep 'version 4.37.1,'
"$L" -j3 "$1"
