# Run from the fresh remote proof directory.
BEGIN {
  print "import Mathlib\nnamespace Mutated" > "Mutated.lean"
  print "import Mathlib\nnamespace Witness" > "Witness.lean"
}
NR==FNR {split($0,a,"[|]");old[a[1]]=a[2];newval[a[1]]=a[3];next}
/^theorem / {
  name=$2
  print "#print axioms KN."name > "queries"
  if (!(name in old)) next
  s=$0
  while(!index(s,":= by ring")){if (getline<=0)exit 5;s=s" "$0}
  j=index(s,old[name]); if(!j)exit 2
  t=substr(s,1,j-1)newval[name]substr(s,j+length(old[name]))
  print t > "Mutated.lean"
  # Specialize the false equality to independent numerical inputs, verify its negation.
  u=t;sub(/^[^(]*\(/,"",u);sub(/ : ℝ.*/,"",u)
  n=split(u,vars," ")
  sub(/^.* : ℝ\) : */,"",t); sub(/ := by ring.*/,"",t)
  w=""; for(i=1;i<=n;i++)w=w" let "vars[i]" : ℝ := " (i+1) ";"
  print "theorem reject_"name" :"w" ¬ ("t") := by norm_num" > "Witness.lean"
  count++
}
END {
  print "end Mutated" > "Mutated.lean"
  print "end Witness" > "Witness.lean"
  if(count!=34)exit 3
}
