#!/bin/bash
# Export only proposals for the completely separate verifier.
set -euo pipefail
ulimit -v 680000
source env.sh
sed -e '/^def total(l,h):/a\ print("spin",l,h)' \
    -e '/^def cell(a,b,u,v,first):/a\ print("u",round(float(u)*100000),round(float(v)*100000))' \
    -e '/^    tot+=exact\[j\]\*bound;break/i\    print(edges[ix],sg,nu[j],st)' src/loss.py >hints.py
date -u
python3 hints.py 256 {0..7} >schedule0 & pid=$!
python3 hints.py 256 {8..15} >schedule1
wait "$pid"
cat schedule0 schedule1 |grep -v '^L ' >schedule
wc -l schedule;date -u
