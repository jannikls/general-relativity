set -eu
python3 -B quart.py nodeA nodeB nodeC
for h in nodeA nodeB nodeC;do python3 -B run.py "$h" refined & done
wait
for h in nodeA nodeB nodeC;do grep '^end ' logs/"$h".refined; done
