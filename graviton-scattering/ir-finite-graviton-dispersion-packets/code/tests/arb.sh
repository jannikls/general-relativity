set -euo pipefail
if [[ "$WORKER" == runA ]]; then
  compiler=(clang++ -std=c++17 -O2 -I/opt/homebrew/include -L/opt/homebrew/lib)
else
  compiler=(g++ -std=c++17 -O2)
fi
if [[ $WORKER == runB ]]; then ulimit -v 1250000; fi
"${compiler[0]}" --version | head -1
for prog in verify gap band; do
  "${compiler[@]}" "src/$prog.cpp" -lflint -lmpfr -lgmp -o "$prog"
  for bits in 256 512;do
    "./$prog" "$bits" > "$prog$bits"
    head -1 "$prog$bits"
    case $prog in
      verify) match="evidence/$WORKER-$bits.tsv";count=296;;
      gap) match="evidence/gap-$WORKER-$bits.tsv";count=7;;
      band) match="";count=5;;
    esac
    test "$(grep -vc '^#' "$prog$bits")" = "$count"
    test "$(tail -1 "$prog$bits")" = '# PASS'
    if [[ -n $match ]];then cmp "$prog$bits" "$match"; echo "$match matches ($count)";fi
  done
  if [[ $prog == band ]];then
    cat band256 band512 | cmp - "evidence/band-$WORKER.tsv"
    echo "band-$WORKER.tsv matches (2 x 5)"
  fi
done
