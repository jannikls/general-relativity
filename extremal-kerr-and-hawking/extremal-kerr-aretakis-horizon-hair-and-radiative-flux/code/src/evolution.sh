#!/usr/bin/env bash
# Work in a fresh directory with drivers and reference data.
set -euo pipefail
name=$1
case "$name" in
 base) workers=2 ;;
 fine) workers=4 ;;
 *) exit 2 ;;
esac
export LC_ALL=C
cxx=${CXX:-c++}
"$cxx" --version | head -1
for prog in evolve march; do
 "$cxx" ${CPPFLAGS:-} -O3 -DNDEBUG -std=c++17 -pthread "$prog.cpp" ${LDFLAGS:-} -lgmpxx -lgmp -o "$prog"
done
test_rows(){
 cmp "$1" "$1.live"
 echo "$1 $(grep -c '^[0-9]' "$1.live") rows identical"
}
for key in extension-"$name" "$name"3 "$name"2; do
 read -r mark sample script base modes bits K p g lo hi < "$key.txt"
 test "$p" = "$workers"
 echo "$key $base $modes $bits $K $p $g $lo $hi"
 "${PYTHON:-python3}" -B -OO sweep.py "$base" "$modes" "$bits" "$K" "$workers" "$g" "$lo" "$hi" > "$key.txt.live"
 test_rows "$key.txt"
done
if test "$name" = fine; then
 { ./march 512 2 256 2 2000 4; ./march 768 2 256 4 2000 4; } > fine-march.log.live
 { ./evolve 224 2 384 80 4 200 400 800 1600 3200
 ./evolve 1024 4 512 112 4 800 1600 3200 6400
 ./evolve 2432 4 512 112 4 12800 25600
 ./evolve 5120 4 512 112 4 51200; } > fine-probes.log.live
 test_rows fine-probes.log
else
 { ./march 640 3 256 2 2000 4; ./march 800 2 256 1 2000 4; } > base-march.log.live
fi
test_rows "$name-march.log"
