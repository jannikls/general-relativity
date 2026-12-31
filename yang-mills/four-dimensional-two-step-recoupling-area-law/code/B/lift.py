import sys
from remote import run
h=sys.argv[1]
flags='-I/opt/homebrew/include -L/opt/homebrew/lib' if h=='nodeA' else ''
limit='' if h=='nodeA' else 'ulimit -v 5500000; '
run(h,['src/lift.cpp','src/arb_core.hpp','src/base.hpp'],limit+'clang++ -O3 -std=c++20 '+flags+' lift.cpp -lflint -lmpfr -lgmp -o lift && '+sys.argv[2],'logs/'+h+'.lift')
