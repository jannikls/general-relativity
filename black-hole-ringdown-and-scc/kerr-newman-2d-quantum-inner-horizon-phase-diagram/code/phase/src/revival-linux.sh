set -eu
export OPENBLAS_NUM_THREADS=1
{
for row in '.965 .25915' '.965 .2593' '.98 .1975' '.98 .1980' '.992 .1255' '.992 .1260';do
  for bits in 256 512;do echo "$bits eq $row 5 9 86 3";done
done
} | xargs -P 3 -n8 "python3" -B balls.py
