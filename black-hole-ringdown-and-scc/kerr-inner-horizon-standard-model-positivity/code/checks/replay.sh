#!/usr/bin/env bash
# Launch at the root of an extracted copy. The build directory is temporary.
set -euo pipefail
export PYTHONDONTWRITEBYTECODE=1 OPENBLAS_NUM_THREADS=1 LC_ALL=C
what=${1:-core}
n=${2:-3}
[[ $n =~ ^[1-4]$ ]] || exit 2
case "$what" in core|gain|levels|matter|scattering|cap|all) ;; *) exit 2;; esac
d=$(mktemp -d)
trap 'rm -rf -- "$d"' EXIT
cp -R src checks data logs predecessor records "$d"
cd "$d"
export TMPDIR="$PWD"
build(){
  "${CXX:-clang++}" -std=c++17 -O3 -ffp-contract=off -pthread -Isrc "$@" -lflint -lmpfr -lgmp -o run
}
if [[ $what == core || $what == all ]];then
  for f in matter/close profile/patch profile/tube;do
    label=${f#*/}
    if [[ $label == close ]];then label=closure;fi
    build "src/$f.cpp"
    for b in 256 512;do ./run "$b" "$n" "$label";echo END "$label" "$b";done
  done | tee core.txt
  python3 checks/records.py core core.txt
fi
if [[ $what == gain || $what == all ]];then
  build src/gain/gain.cpp
  for tag in gain credit;do
    for b in 256 512;do
      ./run "$b" "$n" "$tag" > result
      python3 checks/tally.py "$tag" "$b"
    done
  done | tee gain.txt
  python3 checks/records.py gain gain.txt
fi
if [[ $what == matter || $what == all ]];then
  for tag in core fix direct group extra vertical; do
    build "src/matter/$tag.cpp"
    for b in 256 512;do
      python3 checks/compare.py "$tag" "$b"
      if [[ -s data/ref.txt ]];then
        ./run "$b" "$n" ref >report
        python3 checks/compare.py "$tag" "$b" verify
      fi
    done
  done
fi
if [[ $what == levels || $what == all ]];then
  build predecessor/ladder/levels.cpp
  ./run 320 "$n" 1 2 4 | tee levels.txt
  python3 checks/records.py levels levels.txt
fi
if [[ $what == scattering || $what == all ]];then
  for mode in GRAV MATTER; do
    build -D"$mode" checks/raw.cpp
    ./run | tee -a raw.log
    build -D"$mode" checks/channels.cpp
    ./run | tee -a points
  done
  python3 checks/angular.py < raw.log
  python3 checks/exterior.py
  python3 checks/channels.py < points
  build checks/point.cpp
  ./run | tee test
  python3 checks/profile.py
fi
if [[ $what == cap || $what == all ]];then
  build predecessor/cap/cap.cpp
  for b in 256 512;do ./run "$b" > "cap-$b.txt";done
  python3 predecessor/cap/close.py predecessor/cap/A/base.log
fi
