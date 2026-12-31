#!/bin/bash
# From an empty destination containing copies of src, controls, prior, lean, data, records and COVER_TABLE.md.
set -euo pipefail
export COPYFILE_DISABLE=1
mkdir logs
batch() (
  host=$1
  d=$(ssh "$host" 'mktemp -d /tmp/optics.XXXXXXXX')
  [[ "$d" =~ ^/tmp/optics\.[A-Za-z0-9]{8}$ ]]
  trap 'ssh "$host" "cd / && find $d -depth -delete && test ! -e $d" && echo "$host $d clean" >>logs/cleanup.log' EXIT
  if [ "$host" = lean-host ]; then
    tar -cf - src controls lean |ssh "$host" "cd $d && tar -xf - 2>/dev/null"
    ssh "$host" "cd $d && bash src/prove.sh && tar cf - logs" |tar xf -
  else
    tar -cf - src data |ssh "$host" "cd $d;tar -xf - 2>/dev/null"
    shift
    while [ $# -gt 0 ]; do
      bits=$5
      if [ "$bits" = both ];then bits='';fi
      ssh "$host" "cd $d && EXECUTION_ROLE=$host bash src/$1.sh $2 $3 $4 $bits 2>&1" >"logs/$6.log" 2>&1
      shift 6
    done
  fi
)
batch darwin high peaks 4 peaks both peaks go summit 4 summit both summit go west 4 field 512 west go east 4 field 512 east &
one=$!
batch linux-a go field 15 field 256 field slim north 13 field 512 north slim south 13 field 512 south second fine 9 fine 512 fine512 &
two=$!
batch linux-b go low 4 pocket both low go rest 4 rest both rest go wings 1 wings both wings high axis 4 axis both axis go fine 16 fine 256 fine &
three=$!
batch lean-host &
four=$!
rc=0
for id in "$one" "$two" "$three" "$four";do wait "$id" || rc=1;done
test "$rc" = 0
bash src/check.sh
