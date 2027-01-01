#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
case "${1:-check}" in
  verify) exit 0 ;;
  check|science|data) exec bash src/analyze.sh "${1:-check}" ;;
  lean) exec bash src/lean.sh ;;
  *) exit 2 ;;
esac
