from remote import run
from pathlib import Path
import sys
h,j=sys.argv[1:3]
s=h=='nodeA'
tag=j
if j=='extra':j='fourier'
fl='-I/opt/homebrew/include -L/opt/homebrew/lib' if s else ''
limit='set -e; ' if s else 'set -e; ulimit -v 1600000; ulimit -v; '
tim='/usr/bin/time -l' if s else '/usr/bin/time -v'
flags='-O3 -std=c++20 -ffp-contract=off -fno-fast-math -ftrapv -pthread '
p=['src/'+j+'.cpp',*sorted(map(str,Path('src').glob('*.hpp')))]
cmd=limit+"exec 2>&1; "+'export TMPDIR="$PWD"; uname -sm; clang++ --version; clang++ '+flags+fl+' '+j+'.cpp -lflint -lmpfr -lgmp -o app; '
if j in ['fourier','quart']:
 p+=sorted(map(str,Path('data').glob('*-T2.txt')))
 for b in ([2430,2400,2370] if tag=='quart' else [2430] if tag=='extra' else [2400,2370]):
  for prec in [256,512]:cmd+=f'{tim} ./app {prec} {14 if s else 3} {b}; '
elif j in ['three','refined']:
 p+=sorted(map(str,Path('data').glob('2*.txt')))
elif j=='su2':
 p+=['data/'+n for n in ('overlaps.txt','aux.txt','lower.txt','chains.rat')]
if j not in ['fourier','quart']:
 for prec in [256,512]:cmd+=f'{tim} ./app {prec}; '
run(h,p,cmd,'logs/'+h+'.'+tag)
