#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")/.."
case ${1:-profile} in
  profile|constants) exec python3 -B replay.py "${1:-profile}" ;;
  *) exit 2 ;;
esac
