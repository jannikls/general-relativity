import sys
from remote import run
h=sys.argv[1]
flags='-I/opt/homebrew/include -L/opt/homebrew/lib' if h=='nodeA' else ''
limit='' if h=='nodeA' else 'ulimit -v 5500000; '
run(h,['src/'+n for n in ('su2.cpp','base.hpp','cond.hpp','high.hpp','arb_core.hpp')]+['data/'+n for n in ('overlaps.txt','aux.txt','lower.txt','chains.rat')],limit+'clang++ -O3 -std=c++20 -ftrapv '+flags+' su2.cpp -lflint -lmpfr -lgmp -o su2 && ./su2 256 && ./su2 512','logs/'+h+'.two')
