#!/bin/bash
set -euo pipefail
out=$1
for prog in angular bulk algebra tail_bounds; do
 echo "$prog"
 python3 -B "checks/$prog.py" > "$out/$prog.log"
done
for b in 256 512;do python3 -B checks/boxes.py "$b" > "$out/boxes-$b.log";done
(cd numeric
 g++ -O3 -std=c++17 -DNDEBUG -pthread coeff.cpp -lflint -lmpfr -lgmp -o coeff
 python3 -B coeff.py > "$out/coeff.log"
 cp coeff good
 mkdir historical-test
 cp coeff.cpp historical-test/
 sed 's/hx=r3.v\*sq(W.v)/hx=ze.v*r3.v*sq(W.v)/' cover.cpp > historical-test/cover.cpp
 g++ -O3 -std=c++17 -DNDEBUG -pthread historical-test/coeff.cpp -lflint -lmpfr -lgmp -o historical
 python3 -B ../checks/mixed.py > "$out/mixed.log"
 python3 -B - <<'PY' > "$out/direct.log"
import runpy,json
d=runpy.run_path('direct.py')
with open('../io.json','w') as f: json.dump([d['cases'],d['data'].stdout.split()],f)
PY
)
for b in 256 512;do python3 -B checks/points.py "$b" > "$out/points-$b.log";done
