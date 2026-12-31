#!/bin/bash
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1
root=$PWD
dir=$(mktemp -d)
trap 'cd "$root"; rm -rf -- "$dir"' EXIT
mkdir "$dir/patched"
cp -R src logs "$dir/patched/"
cd "$dir"
export TMPDIR="$PWD"
bash "$root/checks/release.sh"
for b in 256 512;do
  p="patched/logs/linuxA/$b"
  patched-bin/gain "$b" 2 <"$p/jobs.txt" >computed
  cmp "$p/gain.txt" computed
  echo "Full gain $b identical"
done
bash "$root/checks/sanitize.sh"
