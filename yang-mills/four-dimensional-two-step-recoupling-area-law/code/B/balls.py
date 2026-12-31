import sys
from remote import run
h,a,b=sys.argv[1:4]
flags='-I/opt/homebrew/include -L/opt/homebrew/lib' if h=='nodeA' else ''
limit='' if h=='nodeA' else 'ulimit -v 5500000; '
run(h,['src/check.cpp'],limit+'clang++ -O2 -std=c++20 '+flags+' check.cpp -lflint -lmpfr -lgmp -o check && ./check 256 '+a+' '+b+' && ./check 512 '+a+' '+b,'logs/'+h+'.arb')
