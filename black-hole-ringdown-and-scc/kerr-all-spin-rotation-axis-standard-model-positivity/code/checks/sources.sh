#!/bin/bash
set -euo pipefail
root=$PWD
dir=$(mktemp -d)
trap 'cd "$root"; rm -rf -- "$dir"' EXIT
cp -R src lean "$dir/"
cd "$dir"
for line in 'example : False := by sorry' 'example : False := by admit' 'axiom forged : False' 'example : False := sorryAx False true' 'axioms forged : False' 'example : True := by native_decide' '#guard_msgs (drop warning) in\ntheorem forged : False := sorryAx False true';do
 cp "$root/lean/Channels.lean" lean/
 printf '%b\n' "$line" >>lean/Channels.lean
 if bash src/compile.sh Channels >case.log 2>&1;then exit 2;fi
 grep 'did NOT match' case.log
done
echo SOURCES_OK
