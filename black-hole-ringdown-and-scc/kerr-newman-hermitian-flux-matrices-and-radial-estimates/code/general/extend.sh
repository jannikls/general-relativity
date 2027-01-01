#!/bin/bash
set -euo pipefail
# Instrument the isolated full interval solver with a longer decimal export,
# then change discretization parameters. The separate shooting code imports
# no package routines.
export PYTHONPATH=$PWD/src
for mode in original finer; do
  sed 's/amp.str(55)/amp.str(95)/' src/validated.py >probe.py
  if [[ $mode == finer ]]; then
    sed -i -e 's/n=200/n=230/' -e 's/n=215/n=240/' -e 's/n=150/n=170/' -e 's/R(190)/R(210)/' -e 's/(x-rp)\/5/(x-rp)\/6/' probe.py
  fi
  sed -i '/^    return \[L.str/i\    print("raw distance bound",abs(amp-R("0.3160553225663965834302212599062760618894627983916097068")).upper().str(12),"raw radius",amp.rad().str(9))' probe.py
  echo "$mode extended decimal export"
  "$PY" -B -u - <<'PY'
from probe import solve,setup,R
for b in (256,512):
    setup(b)
    data,bound=solve(R(9)/10,R(4)/10,2,95,1,True)
    gain=R(data[1])
    print("lambda, gain",*data[:2])
    if b==512 and not abs(gain-R("0.3160553225663965834302212599062760618894627983916097068")) < R("2.30e-56"):
        raise ValueError("outside printed ball")
    if not abs(gain-R("0.31605532256639658343022125990627606188946279839160970682")) < R("5e-57"):
        raise ValueError("56-digit rounding not confirmed")
    print("confirmed 512-bit radius when applicable and rounding to 56 places, worst",bound.str(12))
PY
done
