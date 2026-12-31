set -eu
export SINGULAR=$(find "$PWD/v" -type f -name Singular | head -1)
. v/bin/activate
export PYTHONUNBUFFERED=1
uname -sm
python -V
python -c 'import flint,sympy;print("python-flint",flint.__version__,"SymPy",sympy.__version__)'
"$SINGULAR" --version | head -1
mkdir -p logs
python rank.py kerr >logs/rank.log
run_stage(){
 echo "running $1"
 python "$1.py" kerr >"logs/$1.log"
}
(
 run_stage lin3
 run_stage check
 run_stage adapt
 run_stage tower
 run_stage jac
 cat logs/jac.log
) & kpid=$!
(
 run_stage general
 run_stage frame
 run_stage next
 run_stage regular
 run_stage aligned
 tail -2 logs/regular.log
) & gpid=$!
run_stage leroy
run_stage one

wait "$gpid"
wait "$kpid"
cmp rank.dat static/rank.dat
cmp balls.dat static/balls.dat
echo "all passed, Arb tables reproduced"
