set -eu
cd layer
python3 -B unpack.py
python3 -B pack.py
for b in 256 512;do BITS=$b python3 -B guards.py > ../logs/guards$b;done
cmp ../logs/guards256 ../logs/guards512
cd ..
for h in nodeA nodeB nodeC;do python3 -B run.py "$h" su2 & done
wait
