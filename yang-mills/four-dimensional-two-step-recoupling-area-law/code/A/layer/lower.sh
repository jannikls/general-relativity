set -eu
for bits in 256 512;do
  BITS=$bits python3 -B lower.py > ../logs/low$bits
done
cmp ../logs/low256 ../logs/low512
cp ../logs/low256 ../data/lower.txt
