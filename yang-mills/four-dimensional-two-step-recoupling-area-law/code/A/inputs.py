from remote import run
from pathlib import Path
import sys
h=sys.argv[1]
s=h=='nodeA'
fl='-I/opt/homebrew/include -L/opt/homebrew/lib' if s else ''
limit='set -e; ' if s else 'set -e; ulimit -v 1600000; ulimit -v; '
tim='/usr/bin/time -l' if s else '/usr/bin/time -v'
flags='-O2 -std=c++20 -ffp-contract=off -fno-fast-math -ftrapv '
files=['src/inputs.cpp','src/arb_core.hpp','src/base.hpp']+['vertex/nodes/'+p for p in ['max5','max7','s6','s6.rat','2430/r5','2430/r7','2430/r9','2430/crude.txt']]
cmd=limit+"exec 2>&1; "+'export TMPDIR="$PWD"; uname -sm; clang++ --version; clang++ '+flags+fl+' inputs.cpp -lflint -lmpfr -lgmpxx -lgmp -o app; '
for prec in [256,512]:cmd+=f'{tim} ./app {prec}; '
run(h,files,cmd,'logs/'+h+'.inputs')
