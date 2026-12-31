set -eu
mkdir -p test/nodes
root="$PWD"
cd test
for bits in 256 512;do
 export BITS="$bits"
 python3 -B "$root"/vertex/engine/input.py 2430
 python3 -B "$root"/vertex/engine/norm.py 2430
 for n in r5 r7 r9 crude.txt high;do
  cmp "$root"/vertex/nodes/2430/"$n" nodes/2430/"$n"
  echo "$bits" "$n" match
 done
done
