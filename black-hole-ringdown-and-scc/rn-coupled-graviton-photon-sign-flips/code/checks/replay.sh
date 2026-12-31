set -eu
h=$1
cd src
date -u >&2

case "$h" in
 seriesA) flags="-I/opt/homebrew/include -L/opt/homebrew/lib";;
 *) flags="";;
esac
c++ --version >&2
for f in panels edges tail moments; do
 c++ -std=c++17 -O3 $flags "$f.cpp" -lflint -o "$f"
done
c++ -std=c++17 -O2 batch.cpp -o batch
mkdir raw
cat > small <<'END'
./moments >raw/moments
for p in 256 512; do while read q n; do ./tail "$q" "$n" "$p"; done <charges.txt; done >raw/tails
sh alltails.sh >raw/add
END
case "$h" in
seriesA)
 sed -e 's/ | .\/batch//' scalar.sh | sed '/^c++/d' | sh >jobs
 for t in 1 2;do echo "./panels 0.992 5 $t 256 104 72 .0009765625 5 10 >raw/0.992-5-$t.log"; done >>jobs
 for q in 0.93843404816 0.93843404825;do echo "./edges $q 32 13 8 256 0 >raw/edge-$q.log";done >>small
 ;;
seriesB)
 sed 's/ | xargs.*//' middle.sh | sh | awk '{print "./panels",$1,$2,$3,512,152,96,".0009765625",$4,13,">raw/"$1"-"$2"-"$3".log"}' >jobs
 for q in 0.98780448535 0.98780448544; do
  sed 's/; \.\/panels /; echo .\/panels /;s/ > raw/ \\>raw/;s/) \&/)/' roots.sh | sh -s "$q" >>jobs
 done
 for q in 0.96502052040 0.96502052049;do echo "./edges $q 26 9 4 256 1 >raw/edge-$q.log";done >>small
 ;;
seriesC)
 sed 's@   \./panels @   echo ./panels @;s/ >raw/ \\>raw/' samples.sh | sh | grep -v '^./panels 0.992 5 ' >jobs
 for arg in '0.93 34 6 4' '0.96 28 5 4' '0.992 18 5 1' '0.98780448535 22 7 2' '0.98780448544 22 7 2'; do
  set -- $arg; echo "./edges $* 256 0 >raw/edge-$1.log" >>small
 done
 echo 'while read q n; do ./tail "$q" "$n" 256; done <more.txt >raw/extras' >>small
 ;;
esac
cat small jobs >&2
case "$h" in
 seriesA) cat small jobs | ./batch;;
 seriesB) ulimit -v 158000; cat small jobs | xargs -P 13 -d '\n' -n1 sh -ec;;
 seriesC) ulimit -v 300000; cat small jobs | xargs -P 8 -d '\n' -n1 sh -ec;;
esac
for f in raw/*; do echo "@ ${f#raw/}"; cat "$f"; done
date -u >&2
