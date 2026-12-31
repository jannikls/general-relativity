clang++ --version
for d in A B; do (
 cd "$d"
 sha256sum -c SHA256SUMS --quiet
 mkdir work; cp src/* data/*.txt data/*.rat work/
 if [ "$d" = A ]; then cp vertex/nodes/{max5,max7,s6,s6.rat,2430/{r5,r7,r9,crude.txt}} work/
 jobs="inputs su2 lift three refined pages"
 else jobs="check su2 lift three"; fi
 cd work
 for j in $jobs; do
  echo "BEGIN $d $j"
  clang++ -O3 -std=c++20 -ffp-contract=off -fno-fast-math -ftrapv -pthread "$j.cpp" -lflint -lmpfr -lgmpxx -lgmp -o app
  for p in 256 512; do
   /usr/bin/time -f 'RSS KiB %M' ./app $p 0.610 0.507 >run
   cat run
   f=$j
   if [ "$d$j" = Bsu2 ]; then f=two; fi
   if [ "$j" = check ]; then f=arb; fi
   python3 - "$f" <<'PY'
import re,sys
run=open('run').read().splitlines()
def key(l):return re.sub(r'(^(bits|precision) \d+).*',r'\1',l)
s=list(map(key,open('../logs/nodeC.'+sys.argv[1]).read().splitlines()))
i=s.index(key(run[0]))
for j,l in enumerate(run):
 assert key(l)==s[i+j],(l,s[i+j])
print('MATCH',sys.argv[1],len(run))
PY
  done
  if [ "$j" = check ]; then
   for p in 256 512; do for x in "0.612 0.507" "0.610 0.510"; do
    if ./app $p $x >bad 2>&1; then exit 7; fi
    tail -3 bad; grep -q 'Assertion.*795' bad
   done; done
  fi
  if [ "$j" = inputs ]; then
   cp s6 good
   sed -i '1s/[^ ]*$/0/' s6
   if ./app 256; then exit 7; fi
   mv good s6
  fi
 done
); done
echo PASS
