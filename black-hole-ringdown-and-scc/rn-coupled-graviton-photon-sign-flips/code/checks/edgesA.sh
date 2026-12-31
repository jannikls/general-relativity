set -eu
cd src
mkdir raw
sh edge-run.sh
for f in raw/*;do echo "@ ${f#raw/}"; cat "$f"; done
