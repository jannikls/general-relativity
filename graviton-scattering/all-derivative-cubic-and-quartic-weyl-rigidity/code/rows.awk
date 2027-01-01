BEGIN {OFS="\t";print "draw","family","r","local_index","power_in_P","leading_coefficient"}
$1=="draw" {
  if(NF!=9 || $2!=++n || $6!="top" || $8!="leading") exit 1
  print $2,$3,$4,$5,$7,$9
}
END {if(n!=428) exit 2}
