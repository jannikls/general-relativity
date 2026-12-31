set -eu
export TMPDIR="$PWD" NL=5
unset COARSE CS TPB DBG S6 S8
for z in tab3_5 tab3_7 tabx_5 tabx_7 o4_5 c4_7 sums_5 team_5; do
 case "$z" in *5) p=7;; *7) p=12;; esac
 clang++ -O3 -std=c++20 -ffp-contract=off -frounding-math -fno-fast-math -pthread -DMKV=$p -I/opt/homebrew/include -L/opt/homebrew/lib "${z%_*}.cpp" -lmpfr -lgmp -o "$z" &
done
wait
for z in tab3_5 tab3_7 tabx_5 tabx_7 o4_5 c4_7 sums_5 team_5; do test -x "$z"; done
./team_5 & t=$!
./tab3_7 r7 max7 0 1e-10 T0.txt 0 1 high xx11
S6=s6 ./tab3_7 r7 max7 1 1e-9 T1.txt 0 1 high 1111 & a=$!
./tabx_7 r7 max7 high N 1 TN.txt & b=$!
./tabx_7 r7 max7 high M1 1 M1.txt & c=$!
./tabx_5 r5 max5 high M2 1 M2.txt & d=$!
EXH=1 ./tabx_7 r7 max7 high M2 1 M2b.txt & e=$!
for x in "0 4" "1 2" "2 4";do set -- $x; ./o4_5 r5 max5 high 1e-10 1311 1e-8 1111 8 O$1.txt $1 $2 & eval o$1=$!; done
wait "$a";wait "$b"
./c4_7 r7 max7 high 1e-10 1111 . 8 >c4.txt
for k in "$c" "$d" "$e" "$o0" "$o1" "$o2" "$t"; do wait "$k"; done
cat part[0-9]* >T2.txt
test $(wc -l < T2.txt) = 3432
./sums_5 3 . 1 >sums2.txt
for f in T2.txt sums2.txt O0.txt O1.txt O2.txt c4.txt;do
 echo artifact "$f" "$(shasum -a 256 "$f"|cut -d' ' -f1)" "$(gzip -c "$f"|base64|tr -d '\n')"
done
