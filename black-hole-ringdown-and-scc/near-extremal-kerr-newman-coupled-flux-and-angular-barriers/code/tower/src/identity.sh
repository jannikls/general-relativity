#!/bin/bash
set -eu
[ "$(uname)" != Linux ] || ulimit -v 620000
uname -sm
date -u
"$py" -c 'import flint,platform; print("Python",platform.python_version(),"python-flint",flint.__version__,"FLINT",flint.__FLINT_VERSION__,"threads",flint.ctx.threads)'
c++ --version | head -1
if [ "$(uname)" = Linux ]; then echo "KiB virtual memory limit per worker"; ulimit -v; fi
echo 'Order 84 control'
NT=84 CAP=10 ./qrtest 1 3 3
NT=84 CAP=.45 ./qrtest 1 3 3
