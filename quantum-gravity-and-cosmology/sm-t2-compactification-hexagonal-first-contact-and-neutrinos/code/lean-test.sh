#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
sha256sum -c - <<'PINS'
78dd6473ccf27b84e266c684ae2ac1b4bb3d1c986a07db13fccfac034edac9fd  Audit.lean
2467167b73e22e0adece66568ec49331b8e75961f6aa1054ab7725927baf2d79  Domain.lean
9dedc801afc77da49180079c3fd8c38142185bfd5b68003dd70c80fca39d7aee  changes.tsv
PINS
: "${PKGS:?Set PKGS to the directory containing the built mathlib and its dependencies}"
p=$(cd "$PKGS" && pwd -P)
lean --version | grep -F 'version 4.37.1,' | grep -F '6be762c4573d'
test "$(git -C "$p/mathlib" rev-parse HEAD)" = 58f6e1abecd1dd1ec62c854c5c1d0aa266502bcf
test -f "$p/mathlib/.lake/build/lib/lean/Mathlib.olean"
sha256sum "$(command -v lean)" "$p/mathlib/.lake/build/lib/lean/Mathlib.olean"
tmp=$(mktemp -d)
trap 'rm -rf -- "$tmp"' EXIT
cp Audit.lean Domain.lean changes.tsv "$tmp/"
cd "$tmp"
export LEAN_PATH=.
for lib in "$p"/*/.lake/build/lib/lean; do LEAN_PATH="$LEAN_PATH:$lib"; done
test "$(grep -c '^theorem ' Audit.lean)" = 70
test "$(grep -c '^theorem ' Domain.lean)" = 5
test ! -e Audit.olean && test ! -e Domain.olean || exit 1
if grep -nE '\b(sorry|sorryAx|admit|axiom|unsafe|native_decide)\b' Audit.lean Domain.lean; then exit 1; fi
for f in Audit Domain; do
  lean -o "$f.olean" "$f.lean" > "$f.out" || { cat "$f.out"; exit 1; }
  awk '/^theorem /{print "Audit." $2}' "$f.lean" > "$f.list"
  diff -u "$f.list" <(awk '/^#print axioms/{print $3}' "$f.lean")
  echo "built $f $(wc -l < "$f.list")"
done
cat Audit.list Domain.list > names
test "$(sort -u names | wc -l)" = 75
test "$(wc -l < names)" = 75
{ echo 'import Domain'; sed 's/^/#print axioms /' names; } > Print.lean
lean Print.lean > ax || { cat ax; exit 1; }
cat ax
cat Audit.out Domain.out | diff -u - ax
awk 'NR==FNR{n[NR]=$1;next} {
 key=sprintf("%c%s%c",39,n[FNR],39)
 if ($0!=key" does not depend on any axioms" && $0!=key" depends on axioms: [propext, Classical.choice, Quot.sound]") exit 1
} END{if(FNR!=75)exit 1}' names ax
echo 'PASS axiom whitelist 75'
# Independently extract statements plus proofs, rename the namespace, retain imports.
for i in $(seq -1 25); do
  f=Change$((i+1))
  awk -F'|' -v mode="$i" '
  BEGIN{ print "import Audit\nnoncomputable section\nopen Real MeasureTheory Set Filter Audit\nnamespace Audit.Check\nset_option maxHeartbeats 700000\nvariable {x y z a b u t k d w L B : ℝ} {ι : Type*}" }
  NR==FNR{if (NF!=3||($1 in src))exit 1; if(mode<=0||FNR==mode){src[$1]=$2;dst[$1]=$3}; rows++;next}
  /^theorem / {split($0,a," "); t=a[2]; use=(t in src); proof=0}
  /^$/{use=0}
  use{ j=index($0,src[t]); b=index($0,":= by")
    if(j){if(proof||(b&&b<j))exit 2; hits[t]++; if(mode>=0) $0=substr($0,1,j-1) dst[t] substr($0,j+length(src[t]))}
    if(b) proof=1;print
  }
  END{if(rows!=25)exit 3;for(k in src)if(hits[k]!=1)exit 4; print "end Audit.Check"}' changes.tsv Audit.lean > "$f.lean"
  if ((i==-1)); then lean "$f.lean"; echo '25 unchanged controls PASS'; continue; fi
  if lean "$f.lean" > "$f.err" 2>&1; then echo "ACCEPTED $f"; exit 1; fi
  awk -v file="$f" -v expected="$((i==0?25:1))" '
  NR==FNR {if(/^theorem /){t=$2;names[++n]=t} map[FNR]=t;next}
  index($0,file".lean:")==1 && /: error/ {split($0,b,":"); nm=map[b[2]]; if(nm=="")exit 2; if(!bad[nm]++)print file,nm,"REJECTED",$0}
  END{if(n!=expected)exit 3;for(k=1;k<=n;k++)if(!bad[names[k]])exit 4}' "$f.lean" "$f.err"
done
echo "PASS 25 collective and individual"
