import sys
from remote import run,Path
h=sys.argv[1]
flags='-I/opt/homebrew/include -L/opt/homebrew/lib' if h=='nodeA' else ''
limit='' if h=='nodeA' else 'ulimit -v 5500000; '
run(h,['src/three.cpp',*sorted(map(str,Path('src').glob('*.hpp'))),*sorted(map(str,Path('data').glob('2*.txt')))],limit+'clang++ -O3 -std=c++20 -ftrapv '+flags+' three.cpp -lflint -lmpfr -lgmp -o three && ./three 256 && ./three 512','logs/'+h+'.three')
