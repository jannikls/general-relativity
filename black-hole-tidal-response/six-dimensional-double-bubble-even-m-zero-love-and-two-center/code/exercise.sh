#!/usr/bin/env bash
# Run in a disposable copy. The trial jobs write into their working directory.
set -euo pipefail
dst="$PWD/results/execution"
mkdir -p "$dst"
for p in boundary sectors; do
 (
 cd "$p"
 if [ "$p" = sectors ]; then cp data/*.json .; fi
 for flag in NONE -O -OO; do
 for file in $(find scripts -name '*.py' | sort); do
 args=
 case "$p/$file" in
 boundary/scripts/threshold.py|boundary/scripts/cross.py) args=256;;
 boundary/scripts/odd.py) args="256 4 1";;
 boundary/scripts/background/grav_exact.py) args="-1,0,1";;
 boundary/scripts/background/grav.py) args=3;;
 boundary/scripts/density.py) args=alt;;
 boundary/scripts/jobs.py|boundary/scripts/dispatch.py|boundary/scripts/chain.py) mkdir -p res256; args="alt outer 256";;
 boundary/scripts/sum.py) python - <<'PY'
import os,json,pathlib
for bits in ('256','512'):
 o=pathlib.Path('res'+bits)
 o.mkdir(exist_ok=True)
 for f in o.glob('*.json'): f.unlink()
 for k in ('dist','alt'):
    for key,pair in json.load(open('data/alpha/'+k+'-'+bits+'.json')).items():
        (o/('n_'+k+'_'+key.replace('/','_')+'.json')).write_text(json.dumps({key:pair}))
PY
 ;;
 sectors/scripts/magnetic.py) args="256 24 13";;
 sectors/scripts/ranks.py) args=1;;
 esac
 result=0
 out="$dst/${p}_${file##*/}.log"
 if [ "$flag" != NONE ]; then out="guard.log"; fi
 python ${flag/NONE/} "$file" $args >"$out" 2>&1 || result=$?
 echo "$p $flag $file $result"
 if [ "$flag" != NONE ]; then grep -q 'requires assertions' "$out" && test "$result" != 0 || exit 91
 elif [ "$result" != 0 ]; then tail -10 "$out"; exit 92; fi
 done
 done
 )
done
