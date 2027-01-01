set -eu
cd "$(dirname "$0")"
for f in Cls Compact Elliptic Obstruction; do
    sh run.sh "$f" > "$f.audit"
done
sh ../scripts/check_lean.sh lean
