# Run inside a disposable copy. Replaces numerical receipts.
set -eu
export PYTHONDONTWRITEBYTECODE=1
batch(){
 pids=""
 for h in nodeA nodeB nodeC;do
   if test "$1" = inputs;then python3 -B inputs.py "$h" &
   else python3 -B run.py "$h" "$1" &
   fi
   pids="$pids $!"
 done
 for p in $pids;do wait "$p";done
}
for job in inputs su2 lift pages fourier extra quart;do batch "$job";done
python3 -B - <<'PY'
from extract import output
from quart import quart
hosts=['nodeA','nodeB','nodeC']
for p,s in [*output(hosts),*output(hosts,True)]:p.write_text(s)
for p,s in quart(hosts):p.write_text(s)
PY
batch three
batch refined
python3 -B leanrun.py
python3 -B breaker.py >logs/exact
python3 -B cleanup_check.py >logs/cleanup
python3 -B verify.py --receipts-only
