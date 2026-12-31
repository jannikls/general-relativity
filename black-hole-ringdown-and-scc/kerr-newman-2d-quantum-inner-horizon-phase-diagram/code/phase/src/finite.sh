set -eu

for row in ".97 .17" ".975 .16" ".98 .16" ".985 .14" ".965 .147" ".95 .28" ".988 .012" ".988 .02" ".99 .105" ".99 .13"; do
 set -- $row
 ADAPT=4 FINE=1.6 V=1 ./fast full "$2" "$1" 4 6 5 4 5 99
done
for cap in 4 5 6; do
 for q in .03 .05; do
  ADAPT=5 HM=$cap FINE=1.8 V=1 ./fast full .99 $q 4 7 5 2 6 99
 done
done
