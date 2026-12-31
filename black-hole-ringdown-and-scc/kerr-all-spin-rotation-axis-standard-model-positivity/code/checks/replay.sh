#!/bin/bash
# Use a matching platform and Python environment. Keep the inputs immutable.
set -euo pipefail
platform=${1:?pass arm or linuxA or linuxB}
case $platform in arm|linuxA|linuxB) ;; *) exit 2;; esac
root=$PWD
dir=$(mktemp -d)
trap 'cd "$root"; rm -rf -- "$dir"' EXIT
cp -R src data "$dir/"
cd "$dir"
for stage in gravity credit contour levels waves four negative ends;do
 bash "src/$stage.sh" "$platform"
done
python3 -B src/rational.py result/256 result/512
bash src/collect.sh
for b in 256 512;do
 diff -r "$root/logs/$platform/$b" "result/$b"
done
if [[ $platform = arm ]];then
 bash src/repeat.sh arm
 diff -r "$root/logs/arm/repeat" repeat
fi
echo REPLAY_OK
