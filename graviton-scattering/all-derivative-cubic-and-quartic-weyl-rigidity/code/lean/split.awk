BEGIN {prefix="import Mathlib\nset_option autoImplicit false\nnamespace Test"; print prefix >"Batch.lean"; print prefix >"Counter.lean"; lines=3}
/^-- change[|]/ {
 if (split($0,t,/[|]/)!=4 || getline!=1 || $1!="theorem" || names[$2]++) exit 2
 name=$2; i=index($0,t[2]); tail=substr($0,i+length(t[2]))
 if (!i || index(tail,t[2]) || t[2]==t[3]) exit 3
 statement=substr($0,1,i-1) t[3] tail
 file=name ".lean"; print prefix >file
 prop=statement; sub(/^theorem [^ ]+ : /,"",prop); sub(/ := by.*$/,"",prop)
 if (prop !~ /^∀ /) exit 4
 print "theorem "name" : ¬ (" prop ") := by\n  intro pf\n  have bad := pf "t[4]"\n  norm_num at bad\n#print axioms Test."name > "Counter.lean"
 start=lines+1
 print statement >file; print statement >"Batch.lean"; lines++
 while(getline && NF) {
 if(!/^  /) exit 5
 print $0 >file; print $0 >"Batch.lean"; lines++
 }
 print "end Test" >file; close(file)
 print name,start,lines; n++
}
END {print "end Test" >"Batch.lean"; print "end Test" >"Counter.lean"; if(n!=42)exit 6}
